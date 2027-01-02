// Written for solidcorex. Apache-2.0.
//! The offset executive (research 80 §6d, row `OF3a`): [`offset_faces`] offsets a body's
//! faces, a distance per face, and joins them by [`Join::Extend`] or [`Join::Round`].
//!
//! **Steps.**
//!
//! 1. Each asked face's surface is offset by kind ([`offset_surfaces`], row `OF2`): a
//!    collapse of a surface is that face's refusal.
//! 2. **Edge meets.** Every edge of an asked face gets the closed-form intersection of its
//!    two faces' new surfaces (`scx_ssi::analytic`'s built pairs), and every vertex of such an
//!    edge the meet of its edges' curves with its faces' surfaces. Unasked neighbours keep
//!    their surfaces and are extended to the moved faces: `scx_local::replace_faces` (78
//!    `LO3`) does exactly this with the topology kept, so it is called, not repeated. A
//!    NURBS face goes on the certified net of its offset, and a pair with no closed form is
//!    traced by the general intersection held to the approximation tolerance (row `OF3n`,
//!    [`crate::meets`]); an uncertified net is [`OffsetUnsupported::Net`].
//! 3. **Reach.** Where the meets cannot follow the old edges (an edge's ends meet or cross,
//!    a pair never meets), the offset changes the topology. A convex body of planes then has
//!    an exact answer: its offset is the intersection of its faces' moved half-spaces, and
//!    one small linear programme decides whether that holds a solid
//!    ([`OffsetError::Collapses`] with the overshoot when it does not). The programme is
//!    charged to the budget, one unit per constraint read; there is no cap.
//! 4. **Gate.** The result's plane faces' loops are read as regions (no crossing), and the
//!    body is checked for faces passing through each other (`scx_check`, `CF3`). A crossing is
//!    [`OffsetUnsupported::TopologyChanges`]: never a self-crossing body.
//!
//! 5. **Topology changes** (row `OF3b`, [`Join::Extend`]). Where the replacement refuses a
//!    change of topology or the gate finds a crossing, a body of planes is offset again by
//!    winding number (`planar`): the raw offset's faces, with step faces where coplanar sides
//!    part, are resolved to where they wind at least once, and the result is gated as in
//!    step 4. A body of planes that is not convex and winds round nothing is
//!    [`OffsetError::NoSolid`].
//!
//! **Round** (row `OF4`). [`Join::Round`] is the extended offset with each edge where the
//! offsets part (convex outward, concave inward) rounded by a ball of the distance, whose
//! centre runs along the old edge: the edge tube, and a vertex ball where three tubes meet.
//! The rounding is `scx_blend`'s rolling ball on the extended offset (steps 1-3, ungated and
//! not resolved by step 5, since the tubes are named by the old edges), then the same gate.
//! A change of topology under [`Join::Round`] stays [`OffsetUnsupported::TopologyChanges`].
//!
//! **Revolutions** (research 74 §104, `CO22`). A closed group of asked faces of revolution
//! about one axis at one distance, smooth across its edges (a spheroid, a NURBS ball, a
//! cavity), is offset whole before the join, each face on the revolution of its offset
//! meridian, under either join; the rest of the asks are joined on the result.
//!
//! **Not built**: topology changes on curved faces (the pin's curved step gaps; a shell
//! reads some as a union of terms, the pin's cut ball among them, `terms`) and under
//! [`Join::Round`]; tangent meets; other procedural faces
//! ([`OffsetUnsupported::Kind`]); a vertex where a traced edge meets a third NURBS face
//! (`OF3n`, undecided). Each is typed, and there is no pipe.

use std::cell::OnceCell;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report, note_owed};
use scx_brep::{
    Brep, EdgeId, EdgeShape, Face, FaceId, FinishCause, GeometryCause, OrientationCause, Origin,
    PcurveWriteError, VertexId,
};
use scx_check::{Finding, Placed, Undecided};
use scx_curve::Curve;
use scx_local::{
    EndsPassed, LeastGap, LocalCause, LocalDefect, LocalError, LocalRefusal, Meter, Motion,
    MoveOptions, MoveRefusal, Offsetting, PastEnd, ReplaceRefusal, ReplaceUnsupported,
    touching_loops_hold,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, DecisionSite, Owed, Proofs};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{LoopId, PlanarError, Segment, SegmentRef, touching_pairs};
use scx_ssi::SsiError;
use scx_surface::{Procedural, SideMargins, Surface};

use crate::bend_holes::{Look, paid};
use crate::breakthrough::Read;
use crate::error::{
    KindWhy, NetWhy, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported,
    TopologyCause, WallContact, something_left,
};
use crate::faces::{asked_faces, offsets_by};
use crate::margin::{extension_margins, outward_sign};
use crate::meets::{
    Meet, MeetFits, continued_ruled, cut_past_folds, fits_past, folds_first, folds_past,
    meet_revolved, meet_surface,
};
use crate::moved_round;
use crate::planar::{BETWEEN, Planar, planar_offset};
use crate::reach::{Reach, convex_reach};
use crate::read_nets::OwnSurfaces;

/// How the offsets of two faces across an edge are joined.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Join {
    /// Each face's offset is extended until it meets its neighbour's.
    Extend,
    /// The offset faces (the slabs' outer sides), with an edge tube where two offsets part
    /// and a vertex ball where tubes meet (research 80 §6f, row `OF4`):
    /// outward the body grown by a ball, inward the body eroded by one.
    Round,
}

/// The result kind of [`offset_faces`]: nothing is skipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Offset {}

impl scx_brep::op::NoSkips for Offset {
    fn never<T>(self) -> T {
        match self {}
    }
}

/// `body` with each face of `asks` offset by its distance away from the material (positive
/// grows a solid there), joined by `join` (module docs).
///
/// The work in the report is the replacement's intersections plus the reach's units and the reading of a
/// second stop passed, which is refused (row PF11267). A face
/// used up on the way is said, once for each event (`FaceUsedUp`, row `PF7500`), and so is a
/// face a flat one went past and left where it was (`LeftStanding`, row `PF8520`), and one whose end
/// it ran on past (`EndRunsOn`, row `PF10599`), and a part of a face that went at once
/// (`PartOfFaceGone`, row `PF13033`); the shells
/// and thickens made of the same steps say nothing of either. The reading for `EndRunsOn` has a grant of its own, 20,000 units, which is
/// outside the work reported; where it ends early `EndRunsOnUnread` says so. An offset that leaves nothing is
/// refused, read off the body it made whatever route made it (row `PF8394`), and so
/// is one that brings two of its shells to touch where nothing joins them (row `PF9487`).
///
/// A patch where two rounds turn a corner of the face they both roll on goes with them and is made again
/// at their new radius about the moved edge, not offset to its parallel, also where every face moves in by
/// less than that radius ([`shell`](crate::shell)).
///
/// Where a flat face goes past the end of one beside it, it stops there: it reaches no further than the plane of
/// that one, and `StoppedAtEnd` names what stays ([`PastEnd::Stop`]). **To make a saved feature again that was made
/// before there was a choice, call [`offset_faces_with`] with [`PastEnd::AsBefore`]:** this function may give it
/// another shape.
///
/// # Errors
///
/// - [`OffsetError::NoFaces`], [`OffsetError::OtherDocument`];
/// - [`OffsetError::Faces`] for a face not in the body, asked twice, with solid on both
///   sides, or whose surface collapses;
/// - [`OffsetError::Collapses`] when the offset leaves no solid, [`OffsetError::NoSolid`]
///   when it leaves none of a body that is not convex;
/// - [`OffsetError::NoRoom`] in place of another refusal of faces all moved in by one
///   distance where the room test shows no room behind them (the pin's `offset_faces_with`,
///   row `PF4533`);
/// - [`OffsetError::Unsupported`]: a tangent or non-closed-form meet, a face of another
///   kind, a change of topology; for [`Join::Round`], unequal distances or an undecided
///   convexity across an edge to round;
/// - [`OffsetError::Round`]: [`Join::Round`]'s tubes and balls refused by the blend;
/// - [`OffsetError::Exhausted`], [`OffsetError::Stopped`];
/// - [`OffsetError::Local`] for the replacement's other refusals and defects.
pub fn offset_faces(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    offset_faces_with(body, asks, join, PastEnd::Stop, cx)
}

/// [`offset_faces`], a flat face that goes past the end of one beside it reaching there as far as the
/// [`PastEnd`] of `options` says; its choice at a plate has no say in an offset. A feature saves the choice with it; one saved before there was a choice is [`PastEnd::AsBefore`].
///
/// # Errors
///
/// As [`offset_faces`], and [`MoveRefusal::PastFold`](scx_local::MoveRefusal::PastFold) where the cut through past an
/// end ([`PastEnd::CutThrough`]) is not made.
pub fn offset_faces_with(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    options: impl Into<MoveOptions>,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let picked: Vec<_> = asks.iter().map(|a| a.0).collect();
    let goes = |&(f, d): &(FaceId, Length)| (f, scx_local::Goes::Out(d.mm()));
    let mut ends = match join {
        Join::Extend => {
            let ask = |i: usize| asks.get(i).map(goes);
            EndsPassed::read(body, (asks.len(), ask), options.into().past_end, cx)
                .map_err(OffsetError::of_read)?
        }
        // A ball round the body has no neighbour's plane to end on.
        Join::Round => EndsPassed::default(),
    };
    let before = cx.scratch.charged();
    let make = |cx: &mut Cx<'_>| match join {
        Join::Extend => {
            let mut budget = cx.budget();
            if let Some(done) = cx.metered(&mut budget, |cx| with_parted(body, asks, cx))? {
                return Ok(done);
            }
            // the look is part of the offset's work, made or not
            let looked = budget.used();
            match cx.metered(&mut budget, |cx| offset_unsaid(body, asks, join, cx)) {
                Ok(mut done) => {
                    done.report = done.report.plus_work(looked);
                    Ok(done)
                }
                Err(e) => {
                    cx.scratch.note_unreported(looked);
                    Err(e)
                }
            }
        }
        Join::Round => offset_unsaid(body, asks, join, cx),
    };
    let done = ends
        .settle(body, make, OffsetError::may_stop, cx)
        .map_err(OffsetError::of_step)??;
    let done = something_left(done)?;
    let done = crate::shells_meet::apart(body, done, cx)?;
    let done = in_all(crate::blends::no_foot_left(body, done, cx)?, cx)?;
    note_said(&done, before, cx);
    let done = done.say_used_up(body, &picked, || {
        cx.stop.check().map_err(|_| OffsetError::Stopped)
    })?;
    let goes: Vec<_> = asks.iter().map(goes).collect();
    let done = scx_local::say_left_standing(done, body, &goes, cx);
    let done = ends.said(done);
    let done = scx_local::say_part_gone(done, body, &goes, cx).map_err(OffsetError::of_read)?;
    let done = scx_local::say_runs_on(done, body, &goes, cx).map_err(OffsetError::of_read)?;
    // A result that touches itself at one point alone says so, as a Boolean's does (PF9027).
    Ok(done.say_pinched(&[body]))
}

/// The offset where a cut has parted a piece of the round at a flat's foot from it: the piece goes along, as
/// in a move ([`scx_local::move_faces_with_parted`]). `None` where there is none.
///
/// # Errors
///
/// [`MoveRefusal::TouchesBlend`] where the piece can't go along, or the faces go
/// different distances; those of the move.
fn with_parted(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let faces: Vec<FaceId> = asks.iter().map(|a| a.0).collect();
    let Some(&(_, d)) = asks.first() else {
        return Ok(None);
    };
    if asks.iter().all(|a| a.1 == d) {
        let made = scx_local::move_faces_with_parted(body, &faces, Motion::Offset(d), cx)
            .map_err(OffsetError::of_step)?;
        return Ok(made.map(Done::kind));
    }
    let before = cx.scratch.charged();
    let faces = scx_local::parted_rounds(body, &faces, cx).map_err(OffsetError::of_step)?;
    if faces.is_empty() {
        return Ok(None);
    }
    let looked = cx.scratch.charged().saturating_sub(before);
    cx.scratch.note_unreported(looked);
    Err(OffsetError::Local(
        MoveRefusal::TouchesBlend { faces }.into(),
    ))
}

/// The offset's error where the ring's is a stop or a spent budget, at whatever stage and however
/// wrapped (row PF9764); `None` where the ring failed, and the general move is tried past it.
fn past_ring(e: LocalError) -> Option<OffsetError> {
    match e {
        LocalError::Boolean(scx_boolean::BooleanError::Exhausted { .. }) => {
            Some(OffsetError::Exhausted)
        }
        e if e.kind() == ErrorKind::Cancelled => Some(OffsetError::Stopped),
        e => e.spent().then_some(OffsetError::Local(e)),
    }
}

/// [`offset_faces`], the faces used up on the way stated in the report and not yet said.
pub(crate) fn offset_unsaid(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    // Two distances for one face are none. Refused before any route is chosen, by the routes' own check: one
    // that takes a piece out or goes by winding number would keep one of the two.
    let mut seen = BTreeSet::new();
    if body.resolution() == cx.doc.resolution() && !asks.iter().all(|a| seen.insert(a.0)) {
        asked_faces(body, asks).map_err(OffsetError::Faces)?;
    }
    let mark = cx.scratch.owed_mark();
    cx.rest_on_poles(body);
    if join == Join::Extend
        && let &[(face, distance)] = asks
        && let Some(mut done) = crate::ring_step::one(body, face, distance, cx)?
    {
        done.settle(cx.scratch, mark);
        return Ok(done);
    }
    // A whole torus (one face) moved out past its hole is the solid's offset, its section
    // outside the axis turned, chosen by geometry before anything is built (the pin's
    // `offset_faces_with` -> `torus_grown_past_its_hole`, #34708). A body with no edges has no
    // join to choose, so the section's round join is the move; the face-by-face move keeps
    // the tube crossing itself through the axis, and refuses. So is a lemon grown past its two
    // points (`past_its_points`, row PF9352), which has no edge to extend either.
    if let [(f, d)] = asks
        && (past_its_hole(body, *f, *d)
            || crate::regions::past_its_points(body, *f, *d, cx.promotes()))
        && let Some(mut done) = crate::regions::by_section(body, asks, Join::Round, cx)?
    {
        done.settle(cx.scratch, mark);
        return Ok(done);
    }
    // At zero radius there is no ring to build. Remove an isolated
    // wall and its end loops before extending the remaining faces.
    if join == Join::Extend {
        let mut budget = cx.budget();
        let made = match crate::drop::closed_wall(body, asks, &mut budget, cx) {
            Ok(Some(mut done)) => {
                done.settle(cx.scratch, mark);
                return Ok(done);
            }
            // declined at no cost, as for every ask but a wall brought to its axis
            Ok(None) if budget.used() == 0 => None,
            // declined by the look at the body's shape: what is left of the budget is the rest's
            Ok(None) => Some(
                counted(
                    &mut budget,
                    cx,
                    |cx| offset_standing(body, asks, join, mark, cx),
                    |d| Some(&d.report),
                )
                .and_then(|made| settled(made?, &mut budget)),
            ),
            Err(e) => Some(Err(e)),
        };
        if let Some(made) = made {
            return made.inspect_err(|_| cx.scratch.note_unreported(budget.used()));
        }
    }
    offset_standing(body, asks, join, mark, cx)
}

/// [`offset_unsaid`] where no wall goes at its axis. `mark` is what the scratch owed when the
/// operation began.
fn offset_standing(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    mark: scx_brep::op::OwedMark,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    // A whole cylinder wall between two planes square to its axis moves by one Boolean with
    // the ring between its radii (the pin's `offset_complete_cylinder`, #27064, row PF3900:
    // `scx_local::ring`), chosen by geometry before anything is built.
    // perf: the ring's revolve and Boolean cost more than the general move on walls it moved
    // before (M6 through hole made smaller: 4.44M -> 14.65M instructions, 3.3x main, 0.029x
    // the pin's 512M); SD row to be filed (PF3900 hand-back).
    // (a face the body does not have is left to the general move's own refusal)
    let ring = match (join, asks) {
        (Join::Extend, [(f, d)]) if body.face(*f).is_some() => {
            scx_local::ring::choose(body, *f, *d).map_err(OffsetError::Local)?
        }
        _ => None,
    };
    // All the arcs of a wall that holes cut, moved past one of the holes (the pin's
    // `cut_cylinder_wall`, #38370), chosen by where the holes stand: the general move keeps every
    // edge and could only refuse it, so what the ring's Boolean refuses stands.
    if join == Join::Extend
        && ring.is_none()
        && let Some(&(_, d)) = asks.first()
        && asks.iter().all(|a| a.1 == d && body.face(a.0).is_some())
        // (a face asked for twice is left to the general move's own refusal)
        && let faces = asks.iter().map(|a| a.0).collect::<Vec<_>>()
        && faces.iter().collect::<BTreeSet<_>>().len() == faces.len()
        && let Some(cut) =
            scx_local::ring::choose_cut(body, &faces, d).map_err(OffsetError::Local)?
    {
        let mut done = scx_local::ring::build(body, &cut, cx)
            .map_err(OffsetError::Local)?
            .kind();
        done.settle(cx.scratch, mark);
        return Ok(done);
    }
    let ringed = match &ring {
        Some(r) => match scx_local::ring::build(body, r, cx) {
            Ok(done) => Some(done.kind()),
            // The pin's own retry (`ops::offset_faces_with`'s `ring_failed`, #27064; RD94,
            // removal PF4287): a ring that fails once built leaves the wall to the general
            // move, which then owes PinRetry on its result.
            Err(e) => match past_ring(e) {
                None => None,
                Some(e) => return Err(e),
            },
        },
        None => None,
    };
    if let Some(mut done) = ringed {
        done.settle(cx.scratch, mark);
        return Ok(done);
    }
    let retried = ring.is_some();
    // A solid with cavities asked whole at one distance is offset shell by shell (PF1901,
    // `crate::by_shell`); any other body face by face.
    let made = crate::by_shell::offset_faces_by_shell(body, asks, join, cx);
    // The whole body moved in by one wall (the pin's solid inset) with its edges rounded,
    // where the join cannot follow the change of topology, is the feature split's cavity (row
    // `PF5321`, the PF1277 route the inward shell takes at the same refusal,
    // `crate::features`); where the split declines the refusal stands.
    // Owed::ScxRetry (PF5346, until PF5339 chooses the split up front from the geometry or
    // PF1491 ports the pin's merge): the join's move runs first and the split only on its
    // `TopologyChanges` refusal, a fallback the pin does not have (its merge selects the
    // regions directly), so a result the split built owes ScxRetry.
    let mut split = false;
    let made = match made {
        Err(e @ OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })) => {
            match whole_inset(body, asks, join) {
                Some(wall) => match crate::features::inset_by_features(body, wall, join, cx)? {
                    Some(mut done) => {
                        split = true;
                        // the features' own solids are none of the body's to name
                        done.report.closed.clear();
                        Ok(done)
                    }
                    None => Err(e),
                },
                None => Err(e),
            }
        }
        made => made,
    };
    let made = match made {
        // A change of topology the join cannot follow is named, where the pin names it, by the
        // face the move closes or the side a plane passes (row `PT16`, `crate::closes`).
        Err(
            e @ (OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
            | OffsetError::WallsTouch { .. }
            | OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
                ReplaceRefusal::ConePastApex { .. },
            )))),
        ) if !crate::edges_meet::is(&e) => {
            let found = match &e {
                OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces, .. }) => {
                    faces.as_slice()
                }
                _ => &[],
            };
            Err(crate::closes::named(body, asks, found, cx).unwrap_or(e))
        }
        made => made,
    };
    // The pin tests the room behind faces moved in before it moves them (`offset_faces_with`,
    // `face_offset_room_of_proved`, `NoRoom`); here only a move already refused reads it, so no
    // move that builds pays for it or is refused for it. Argument refusals, a stop, running
    // out and a defect keep their own names.
    let made = match made {
        Err(e)
            if !matches!(
                e,
                OffsetError::NoFaces
                    | OffsetError::OtherDocument
                    | OffsetError::Faces(
                        OffsetFacesError::NoFace { .. }
                            | OffsetFacesError::Repeated { .. }
                            | OffsetFacesError::Interior { .. }
                    )
            ) && !matches!(
                e.kind(),
                ErrorKind::Cancelled | ErrorKind::Exhausted | ErrorKind::Defect
            ) =>
        {
            match no_room(body, asks, cx)? {
                Some(no_room) => Err(no_room),
                None => Err(e),
            }
        }
        made => made,
    };
    made.map(|mut done| {
        if retried {
            cx.scratch.owe(Owed::PinRetry, None);
        }
        if split {
            cx.scratch.owe(Owed::ScxRetry, None);
        }
        done.settle(cx.scratch, mark);
        done
    })
}

/// The wall where `asks` moves every face of `body` in by one distance, each once, with
/// its edges rounded (the pin's solid inset); `None` otherwise. Only [`Join::Round`]: its
/// inward move is the body eroded by a ball, and the erosion of the body less its pockets is
/// the eroded body less the pockets grown by the same ball, the split's cavity exactly
/// (`crate::features`). An extended join is no erosion (a concave edge's offsets meet in a
/// sharp crease, a pocket's convex edges grow sharp), so the split is not its result.
fn whole_inset(body: &Brep, asks: &[(FaceId, Length)], join: Join) -> Option<Length> {
    let &(_, wall) = asks.first()?;
    let asked: BTreeSet<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    (join == Join::Round
        && wall.mm() < 0.0
        && asks
            .iter()
            .all(|&(_, d)| d.mm().to_bits() == wall.mm().to_bits())
        && asked.len() == asks.len()
        && body.faces().all(|f| asked.contains(&f.id()))
        && asked.iter().all(|&f| body.face(f).is_some()))
    .then_some(wall)
}

/// [`OffsetError::NoRoom`] where every face of `asks` moves in by one distance and the room
/// test of that move ([`crate::room::face_offset_room`], the pin's
/// `face_offset_room_of_proved` as `offset_faces_with` asks it) shows no room behind them;
/// `None` where it shows room or claims nothing, or the faces move by several distances or out.
/// An unproved `NotShown` (a point deep enough was found and its certificate failed) is also
/// `None`: there the pin's own certificate passes and it does not refuse `NoRoom` (a hollow
/// cube moved in by half its wall builds at the pin), so scx keeps its own refusal.
fn no_room(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &Cx<'_>,
) -> Result<Option<OffsetError>, OffsetError> {
    let Some(&(_, d)) = asks.first() else {
        return Ok(None);
    };
    let d = d.mm();
    if !(d.is_finite() && d < 0.0) || asks.iter().any(|&(_, e)| e.mm().to_bits() != d.to_bits()) {
        return Ok(None);
    }
    let picked: Vec<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    let mut budget = cx.budget();
    // perf: the room search runs only here, on a move already refused; measured in the PF4533
    // slice report.
    Ok(
        match crate::room::face_offset_room(body, &picked, -d, &mut budget, cx.stop)? {
            Some(crate::room::WallRoom::NotShown {
                needs,
                deepest,
                unproved: false,
            }) => Some(OffsetError::NoRoom {
                wall: Length::from_mm(-d),
                needs: Length::from_mm(needs),
                deepest: deepest.map(Length::from_mm),
            }),
            _ => None,
        },
    )
}

/// The offset of an end that passes the roof of a notch in a bevel beside it, made with the bevel's
/// corner filled, and the bevel cut again (row `PF11454`, [`scx_local::without_notched_bevels`]); `None`
/// for any other. The steps share `budget`, which has paid for the look whatever comes of it.
///
/// Before all the join does: past the bevel's far edge the notch would be an opening inside the end,
/// whose floor goes with it, and what is read off a move is read off that of the filled body.
fn off_notched_bevels(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    if body.resolution() != cx.doc.resolution() {
        return Ok(None);
    }
    let by: Vec<(FaceId, f64)> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    let filled = cx
        .metered(budget, |cx| {
            scx_local::without_notched_bevels(body, &by, false, |_, _| Ok(true), cx)
        })
        .map_err(OffsetError::of_step)?;
    let filled = match filled {
        scx_local::Notched::No => return Ok(None),
        // The offset's own routes leave a strip over the notch there and say nothing. The direct move
        // builds the corner or refuses it.
        scx_local::Notched::Corner => {
            let done = cx.metered(budget, |cx| crate::direct::flats_out(body, asks, cx))?;
            let Some(mut done) = done else {
                return Ok(None);
            };
            let said = &mut done.report;
            said.work = budget.used().max(said.work);
            return Ok(Some(done.kind()));
        }
        scx_local::Notched::Filled(filled) => filled,
    };
    let moved = after(filled.body(), asks, filled.first(), budget, cx)?;
    let mut done = cx
        .metered(budget, |cx| filled.bevelled(body, moved, cx))
        .map_err(OffsetError::of_step)?;
    cx.metered(budget, |cx| gate_moved(&mut done.body, cx))?;
    let said = &mut done.report;
    said.work = budget.used().max(said.work);
    Ok(Some(done))
}

/// The faces `first` of `asks` offset, and then the others on what that makes
/// ([`scx_local::Unbevelled::first`]).
fn after(
    body: &Brep,
    asks: &[(FaceId, Length)],
    first: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let step = |body: &Brep, asks: &[(FaceId, Length)], budget: &mut Budget, cx: &mut Cx<'_>| {
        let op = |cx: &mut Cx<'_>| offset_faces_by(body, asks, Join::Extend, cx);
        counted(budget, cx, op, |d| Some(&d.report))?
    };
    if first.is_empty() {
        return step(body, asks, budget, cx);
    }
    // Each pick with how far it goes, looked up once for each face it went to.
    let mut by = BTreeMap::new();
    let (mut one, mut rest) = (Vec::new(), Vec::new());
    for &(f, d) in asks {
        crate::direct::tick(cx, budget)?;
        if first.contains(&f) {
            one.push((f, d));
        } else {
            rest.push(f);
            by.insert(f, d);
        }
    }
    let done = step(body, &one, budget, cx)?;
    let rest = scx_local::went(&done.changes, rest, budget, cx).map_err(OffsetError::of_step)?;
    let rest: Vec<_> = rest
        .into_iter()
        .filter_map(|(now, was)| Some((now, *by.get(&was)?)))
        .collect();
    let mut done = if rest.is_empty() {
        done
    } else {
        let next = step(&done.body, &rest, budget, cx)?;
        done.then(next)
    };
    let said = &mut done.report;
    said.work = budget.used().max(said.work);
    Ok(done)
}

/// [`offset_faces`] with the join's own refusals as they stand, for a caller that offsets
/// some faces of a body and keeps the rest (the pin's local operation, [`Offsetting::Faces`]).
pub(crate) fn offset_faces_by(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let read = flanks_apart(body, asks, cx)?;
    let done = past_notches(body, asks, (join, true), read, cx)
        .inspect_err(|_| cx.scratch.note_unreported(read))?;
    apart(body, asks, done, cx)
}

/// [`offset_faces_by`] with [`Join::Extend`] as a route of the direct move, which has looked for a
/// notched bevel itself. The offset gives it the corners it finds, so it must not look again.
pub(crate) fn offset_faces_looked(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let read = flanks_apart(body, asks, cx)?;
    let done = past_notches(body, asks, (Join::Extend, false), read, cx)
        .inspect_err(|_| cx.scratch.note_unreported(read))?;
    apart(body, asks, done, cx)
}

/// [`offset_faces_by`] past the reading of the threads, which took `read`. It looks for a notched bevel
/// where `look` says so.
fn past_notches(
    body: &Brep,
    asks: &[(FaceId, Length)],
    (join, look): (Join, bool),
    read: u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let mut budget = cx.budget();
    budget.record(read);
    within(&mut budget)?;
    if look && join == Join::Extend {
        let since = cx.scratch.unreported();
        let made = off_notched_bevels(body, asks, &mut budget, cx).inspect_err(|_| {
            // all it charged beside what its failed step has told
            let told = cx.scratch.unreported() - since;
            let spent = budget.used() - read;
            cx.scratch.note_unreported(spent.saturating_sub(told));
        })?;
        if let Some(done) = made {
            return Ok(done);
        }
    }
    let looked = budget.used();
    let mut done = cx
        .metered(&mut budget, |cx| faces_moved(body, asks, join, cx))
        .inspect_err(|_| cx.scratch.note_unreported(looked - read))?;
    // What the threads' reading and the look for a notched bevel cost is the offset's too.
    let said = &mut done.report;
    said.work = said.work.saturating_add(looked);
    Ok(done)
}

/// [`offset_faces_by`] with no threads that meet and no notched bevel in the way.
pub(crate) fn faces_moved(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let done = offset_faces_as(body, &OwnSurfaces::new(), asks, Offsetting::Faces, join, cx)?.done;
    // A boss on a face, its foot past the face's edge at the new place, stays whole (PF8548).
    // The pin leaves it cut open.
    let picked: Vec<FaceId> = asks.iter().map(|a| a.0).collect();
    let done =
        scx_local::without_cut_open(body, &picked, done, cx).map_err(OffsetError::of_move)?;
    // The web tips are read on what the whole offset left of the limit.
    let done = in_all(done, cx)?;
    scx_local::without_web_tips(body, done, cx).map_err(OffsetError::of_move)
}

/// `done`, whose last steps each had a budget of their own: [`OffsetError::Exhausted`] where the work
/// it reports, theirs counted, is past the limit.
fn in_all(done: Done<Offset>, cx: &Cx<'_>) -> Result<Done<Offset>, OffsetError> {
    let (mut whole, report) = (cx.budget(), &done.report);
    whole.record(report.work);
    within(&mut whole)?;
    Ok(done)
}

/// Notes in the scratch what `done` says of its work and no step noted there, the scratch having
/// stood at `before`: a caller that keeps its own balance reads it from the scratch.
pub(crate) fn note_said(done: &Done<Offset>, before: u64, cx: &mut Cx<'_>) {
    let report = &done.report;
    let noted = cx.scratch.charged() - before;
    cx.scratch.note_charged(report.work.saturating_sub(noted));
}

/// [`offset_faces_by`] for a body offset whole (the pin's shell or solid offset,
/// [`Offsetting::Body`]): the shell's and the thin wall's routes, which read a change of
/// topology to take their fallbacks.
pub(crate) fn offset_body_by(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    offset_faces_opened(body, asks, &BTreeSet::new(), join, cx).map(|g| g.done)
}

/// [`offset_body_by`] for a shell's cavity: `open` are the shell's open faces, the faces not
/// asked that the cavity opens through (the pin's shell faces). A wall tangent to a flat one
/// is stepped to it, never extended across (`scx_local::replace_faces_opened`). With the
/// offset, the body its route's gate passed whole where it has one ([`Gated`]).
pub(crate) fn offset_faces_opened(
    body: &Brep,
    asks: &[(FaceId, Length)],
    open: &BTreeSet<FaceId>,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    // An inward offset (every distance below zero) is the pin's inset.
    let inset = asks.iter().all(|&(_, d)| d.mm() < 0.0);
    let read = flanks_apart(body, asks, cx)?;
    // the move is on what that left of the limit
    cx.scratch.note_charged(read);
    let as_body = Offsetting::Body { open, inset };
    let mut made = crate::shell::on_the_rest(read, cx, |cx| {
        offset_faces_as(body, &OwnSurfaces::new(), asks, as_body, join, cx)
    })
    .inspect_err(|_| cx.scratch.note_unreported(read))?;
    made.done.report.extend(Report::empty(read));
    made.done = apart(body, asks, made.done, cx)?;
    Ok(made)
}

/// `done`, the offset of `asks` of `body`, where no round it moved between two parted bars runs into another
/// face ([`crate::parted_bars::rounds_clear`]), with that reading in its report. Only an offset with every
/// distance inward is read.
fn apart(
    body: &Brep,
    asks: &[(FaceId, Length)],
    mut done: Done<Offset>,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    if asks.iter().any(|&(_, d)| d.mm() >= 0.0) {
        return Ok(done);
    }
    let Done { report, .. } = &done;
    let made = report.work;
    let read = crate::shell::on_the_rest(made, cx, |cx| {
        crate::parted_bars::rounds_clear(body, &done.body, cx)
    })
    .inspect_err(|_| cx.scratch.note_unreported(made))?;
    done.report.extend(Report::empty(read));
    Ok(done)
}

/// That no two flanks of a thread of `body` come together as its faces move by `asks` (row
/// `PF11388`, `crate::thread_bands::flanks_meet`): moved past each other they may leave a sound body of
/// another shape. What the reading took.
///
/// # Errors
///
/// [`TopologyCause::ThreadFlanksMeet`], naming the two; the stop and the budget.
fn flanks_apart(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<u64, OffsetError> {
    let by: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    cx.own_budget(|budget, cx| {
        let work = &mut crate::thread_bands::Work {
            budget,
            stop: cx.stop,
        };
        let moved = |f: FaceId| by.get(&f).copied().unwrap_or(0.0);
        match crate::thread_bands::flanks_meet(body, moved, work)? {
            None => Ok(budget.used()),
            Some(met) => Err(met.refusal()),
        }
    })
}

/// An offset, with the body its route's gate passed whole where the route ends on one (row
/// `PF2337`): a body every pair of whose faces the gate asked whether they cross, or that
/// its construction decided (`gated_pairs`). A shell reads it to leave unasked the pairs of
/// its cavity's faces copied from that body unchanged.
pub(crate) struct Gated {
    /// The offset.
    pub(crate) done: Done<Offset>,
    /// The body the gate passed; `None` where the route's last step is not one (a feature put
    /// back on, holes drilled again, a meridian section, a blend made again, a rebuild by
    /// winding number, the rounded join).
    pub(crate) passed: Option<Passed>,
}

/// Which body a [`Gated`] offset's gate passed.
pub(crate) enum Passed {
    /// The offset's body as it stands.
    Result,
    /// This body, of the same ids, before a last step that keeps every id but may change
    /// surfaces (`read_nets::back`): a face of the result is the gated one only where the two
    /// are the same by identity.
    Before(Brep),
}

impl Gated {
    /// An offset whose body is the one its gate passed.
    const fn passed(done: Done<Offset>) -> Self {
        Self {
            done,
            passed: Some(Passed::Result),
        }
    }

    /// An offset whose route ends on no gated body.
    pub(crate) const fn unpassed(done: Done<Offset>) -> Self {
        Self { done, passed: None }
    }

    /// The offset with its changes and work merged into an earlier step's by `merge`, which
    /// keeps the body as it is (a route that carried or cut a piece first).
    pub(crate) fn after(self, merge: impl FnOnce(Done<Offset>) -> Done<Offset>) -> Self {
        Self {
            done: merge(self.done),
            passed: self.passed,
        }
    }
}

/// The offset of `asks` as `offsetting` stands for ([`offset_faces_by`],
/// [`offset_faces_opened`]). `own` holds the own surfaces of the faces of `body` that stand on
/// their nets: a round is known by the surfaces it was rolled on.
fn offset_faces_as(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(OffsetError::OtherDocument);
    }
    if asks.is_empty() {
        return Err(OffsetError::NoFaces);
    }
    // Procedural faces asked or beside an asked face are offset on their nets (PF1050,
    // `crate::read_nets`), as the pin's B-spline bases are.
    if let Some(read) = crate::read_nets::read(body, asks, cx)? {
        let done = offset_faces_as(&read.body, &read.own, asks, offsetting, join, cx)?;
        return crate::read_nets::back(read, asks, done, cx);
    }
    // A thread's end round whose seam the screw's end crosses is turned half a turn first,
    // as the pin's `RoundedSeam::Turn` (row PF4597, `crate::rounded_seam`); the face ids stand.
    if let Some(turn) = crate::rounded_seam::crossed(body, asks)
        && let Some(step) = crate::rounded_seam::turned(body, &turn, cx)
    {
        let done = offset_faces_as(&step.body, own, asks, offsetting, join, cx)?;
        return Ok(done.after(|d| step.then(d)));
    }
    // What the looks at a ring and at closed groups of revolutions read is on one balance with the way they
    // choose, and in its report.
    let mut budget = cx.budget();
    let way = ring_way(body, asks, offsetting, &mut budget, cx)
        .inspect_err(|_| cx.scratch.note_unreported(budget.used()))?;
    let looked = budget.used();
    let step = |cx: &mut Cx<'_>| match way {
        RingWay::OnTori(on) => offset_faces_as(&on, own, asks, offsetting, join, cx),
        RingWay::Kept(made) => by_section_else(*made, body, asks, join, cx),
        RingWay::Join(carried) => joined_or_smooth(body, own, asks, offsetting, join, *carried, cx),
    };
    let mut made = cx
        .metered(&mut budget, step)
        .inspect_err(|_| cx.scratch.note_unreported(looked))?;
    let said = &mut made.done.report;
    said.work = said.work.saturating_add(looked);
    Ok(made)
}

/// The way an offset goes, told from its body ([`ring_way`]).
enum RingWay {
    /// A ring on splines, whole or in pieces, on its torus: this body, of the same ids, is offset.
    OnTori(Brep),
    /// A ring cut aside, offset with its pieces and their cuts, or its gate's refusal.
    Kept(Box<Result<Gated, OffsetError>>),
    /// The join, of what the closed groups of revolutions carried leave of the asks.
    Join(Box<Result<Option<crate::revolved::Carried>, OffsetError>>),
}

/// The way the offset of `asks` goes. All that finding it takes is on `budget`, a refusal's too.
fn ring_way(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<RingWay, OffsetError> {
    let on = on_balance(budget, cx, |budget, cx| {
        crate::revolved::on_tori(body, asks, budget, cx)
    })?;
    if let Some(on) = on {
        return Ok(RingWay::OnTori(on));
    }
    // A ring on tori cut on curves the join doesn't build keeps its pieces and their cuts, told from the body
    // (`crate::revolved::cut_aside`): no retry, so nothing is owed.
    let aside = on_balance(budget, cx, |budget, cx| {
        crate::revolved::cut_aside(body, asks, budget, cx.stop)
    })?;
    if aside {
        let step = |cx: &mut Cx<'_>| {
            let Some(mut c) = crate::smooth::carry(body, asks, cx)? else {
                return Ok(None);
            };
            // on the balance with the looks, so its report leaves it out
            cx.scratch.note_charged(c.work);
            let made = gate_as(&mut c.body, offsetting, cx);
            Ok::<_, OffsetError>(Some(
                made.map(|()| Gated::passed(Done::new(c.body, c.changes, Report::empty(0)))),
            ))
        };
        if let Some(made) = counted(budget, cx, step, |_| None::<&Report<Offset>>)?? {
            return Ok(RingWay::Kept(Box::new(made)));
        }
    }
    // Closed groups of revolutions are offset whole first (research 74 §104, `CO22`); the
    // join takes the rest on the carried body, whose face ids stand.
    let carried = on_balance(budget, cx, |budget, cx| {
        crate::revolved::carry(body, asks, budget, cx)
    });
    Ok(RingWay::Join(Box::new(carried)))
}

/// Runs `look`, which charges `budget` itself, and notes in the scratch what it charged and no step in it noted
/// there: a caller that keeps its own balance reads it from the scratch.
fn on_balance<'d, T>(
    budget: &mut Budget,
    cx: &mut Cx<'d>,
    look: impl FnOnce(&mut Budget, &mut Cx<'d>) -> T,
) -> T {
    let (used, charged) = (budget.used(), cx.scratch.charged());
    let made = look(budget, cx);
    let noted = cx.scratch.charged() - charged;
    let spent = budget.used() - used;
    cx.scratch.note_charged(spent.saturating_sub(noted));
    made
}

/// The join of what `carried` left of the asks, or of all of them where nothing is carried, with the smooth carry
/// and the meridian section after a refusal.
fn joined_or_smooth(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    join: Join,
    carried: Result<Option<crate::revolved::Carried>, OffsetError>,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    let made = match carried {
        Err(e) => Err(e),
        // A smooth body of closed-form faces asked whole at one distance keeps its topology
        // (row `PT16`, `crate::smooth`): read only where the face-by-face join refuses it.
        Ok(None) => {
            let since = (cx.scratch.charged(), cx.scratch.unreported());
            match joined(body, own, asks, offsetting, join, cx) {
                Err(e) if smooth_may_follow(&e) => smoothed(body, asks, offsetting, e, since, cx),
                made => made,
            }
        }
        // the carry's work is on the caller's balance
        Ok(Some(c)) if c.rest.is_empty() => {
            let mut done = Done::new(c.body, c.changes, Report::empty(0));
            gate_told(&mut done, offsetting, cx).map(|()| Gated::passed(done))
        }
        Ok(Some(c)) => joined(&c.body, own, &c.rest, offsetting, join, cx)
            .map(|g| g.after(|done| Done::new(c.body, c.changes, Report::empty(0)).then(done))),
    };
    by_section_else(made, body, asks, join, cx)
}

/// `made`, or after its refusal what the ball and the meridian section have to say of the body.
fn by_section_else(
    made: Result<Gated, OffsetError>,
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    match made {
        // A ball offset inward by its radius or more leaves no solid (research 80 `OF10`).
        Err(e) if ball_reach(body, asks, &e).is_some() => Err(OffsetError::Collapses {
            short: ball_reach(body, asks, &e).unwrap_or(0.0),
        }),
        // A face that collapses, a cone's apex the round join would ball, a change of
        // topology, a seam or a meet the face-by-face join cannot follow: a solid of
        // revolution offset whole is read in its meridian plane, where the offset is exact
        // by construction (research 74 §97 and §99, `CO18`, `CO19`, `CO20`); any other
        // body keeps the refusal.
        // scx's own retry (RD54, PF1221): what the section builds owes `Owed::ScxRetry`.
        // Removal: read a solid of revolution offset whole in its section up front.
        Err(e) if sectioned(&e) => match crate::regions::by_section(body, asks, join, cx)? {
            Some(done) => {
                cx.scratch.owe(Owed::ScxRetry, None);
                Ok(Gated::unpassed(done))
            }
            None => Err(e),
        },
        made => made,
    }
}

/// Whether the smooth carry may be tried after the join's answer `e`: the join declines the body, and it is the
/// body it declines, not the caller's grant that ran out in it. A stop and a defect are answers of their own.
const fn smooth_may_follow(e: &OffsetError) -> bool {
    e.declines() && !e.out_of_work()
}

/// The body the join declined with `refused`, carried smooth (`crate::smooth`) on what the join left of the
/// grant; `refused` where it isn't carried. `since` is what the scratch had charged, and had unreported, before the join.
///
/// scx's own retry (RD54, PF1221): what the carry builds owes [`Owed::ScxRetry`]. Removal: decide the carry up
/// front from the body's faces and the distances.
fn smoothed(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    refused: OffsetError,
    since: (u64, u64),
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    let mut left = cx.budget();
    let charged = cx.scratch.charged().saturating_sub(since.0);
    left.record(charged.max(cx.scratch.unreported().saturating_sub(since.1)));
    within(&mut left)?;
    cx.metered(&mut left, |cx| {
        let Some(c) = crate::smooth::carry(body, asks, cx)? else {
            return Err(refused);
        };
        let mut done = Done::new(c.body, c.changes, Report::empty(c.work));
        gate_told(&mut done, offsetting, cx)?;
        cx.scratch.owe(Owed::ScxRetry, None);
        Ok(Gated::passed(done))
    })
}

/// Whether `body` is one face on a torus whose tube, grown by `d`, passes the axis (the pin's
/// `torus_grown_past_its_hole` test: `R > 0`, `r + d > R`, finite; a horn torus, `r + d = R`,
/// is left to the general move as the pin leaves it).
fn past_its_hole(body: &Brep, f: FaceId, d: Length) -> bool {
    let mut faces = body.faces();
    let (Some(only), None) = (faces.next(), faces.next()) else {
        return false;
    };
    if only.id() != f {
        return false;
    }
    let Surface::Torus(t) = only.surface() else {
        return false;
    };
    let (big, tube) = (t.major().mm(), t.minor().mm() + d.mm());
    big > 0.0 && tube > big && tube.is_finite()
}

/// The faces of `asks` offset one by one and joined by `join`.
fn joined(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    // A branch that the inward offset erodes away whole is taken off first, and the rest
    // offset (the pin's `extinct_branches`, `crate::extinct`).
    if join == Join::Extend
        && let Some(cut) = crate::extinct::without_branches(body, asks, cx)?
    {
        let rest: Vec<(FaceId, Length)> = asks
            .iter()
            .copied()
            .filter(|&(f, _)| cut.body.face(f).is_some())
            .collect();
        return Ok(
            joined(&cut.body, own, &rest, offsetting, join, cx)?.after(|done| cut.then(done))
        );
    }
    // A flat face alone pushed to where its walls close it, or past, with another part of the
    // body in the tip they make: the tip is joined to the body, or cut from it (`crate::tip`).
    // What it and the looks below read is on one balance with the routes they leave the move to.
    let mut budget = cx.budget();
    if join == Join::Extend
        && let Some(done) = crate::tip::joined(body, asks, &mut budget, cx)?
    {
        return Ok(Gated::unpassed(done));
    }
    let made = looked(body, own, asks, offsetting, join, &mut budget, cx);
    made.inspect_err(|_| cx.scratch.note_unreported(budget.used()))
}

/// [`joined`] with every branch and tip off, on `budget`, which a refusal has yet to note: with what the look
/// for a tip took.
fn looked(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    join: Join,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    let mut look = Look::of(body, cx);
    // A hole through a round that follows the move is filled, the move made without it, and the
    // hole drilled again (the pin's #37621, `crate::bend_holes`).
    if join == Join::Extend
        && let Some(hole) = crate::bend_holes::filled(&mut look, own, asks, offsetting, budget, cx)?
    {
        // The drilling goes on with what the move left of the grant.
        let step = |cx: &mut Cx<'_>| joined(&hole.cut.body, own, &hole.asks, offsetting, join, cx);
        let mut moved = counted(budget, cx, step, |g| Some(&g.done.report))??.done;
        // The budget has the move's work: what the drilling reports is its own, with what the move said.
        moved.report = Report {
            work: 0,
            ..moved.report
        };
        let done = counted(
            budget,
            cx,
            |cx| hole.drilled(moved, cx),
            |d| Some(&d.report),
        )??;
        return settled(done, budget).map(Gated::unpassed);
    }
    // The flat of a bar alone, moved to where its round wall ends, is taken off.
    if join == Join::Extend
        && matches!(offsetting, Offsetting::Faces)
        && let Some(done) = crate::direct::pull::to_tangency(body, asks, budget, cx)?
    {
        return Ok(Gated::unpassed(done));
    }
    // A flat face that closes between others moved with it is taken out where it does, and the
    // move made in steps (row `PF10121`, `crate::between`). Read before the lens, whose deletion on
    // the body as given is no place such a move goes through.
    let mut hairs = Vec::new();
    if join == Join::Extend && matches!(offsetting, Offsetting::Faces) {
        let (read, before) = (budget.used(), cx.scratch.charged());
        let walked = crate::between::staged(body, own, asks, &mut hairs, budget, cx);
        // what it read by itself is noted as its steps' work is
        let noted = cx.scratch.charged() - before;
        cx.scratch
            .note_charged((budget.used() - read).saturating_sub(noted));
        if let Some(done) = walked? {
            held(&hairs, asks, &done, budget, cx)?;
            return settled(done, budget).map(Gated::unpassed);
        }
    }
    // What they read and leave to the routes below is counted with them.
    if budget.used() == 0 {
        return joined_whole(&mut look, own, asks, offsetting, join, cx);
    }
    let Gated { done, passed } = counted(
        budget,
        cx,
        |cx| joined_whole(&mut look, own, asks, offsetting, join, cx),
        |g| Some(&g.done.report),
    )??;
    held(&hairs, asks, &done, budget, cx)?;
    let done = settled(done, budget)?;
    Ok(Gated { done, passed })
}

/// [`crate::between::hairs_held`] on what was made, noted as the steps' work is; a refusal is noted by [`joined`].
fn held(
    hairs: &[FaceId],
    asks: &[(FaceId, Length)],
    made: &Done<Offset>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    let before = budget.used();
    let read = crate::between::hairs_held(hairs, asks, made, budget, cx.stop);
    cx.scratch.note_charged(budget.used() - before);
    read.map(drop)
}

/// [`joined`] in one move: nothing closes on the way that the steps of `crate::between` take out. `look` is
/// the one at the body, which knows what the looks before read of it.
fn joined_whole(
    look: &mut Look<'_>,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    let body = look.body;
    if join == Join::Round {
        return crate::round::round(body, asks, offsetting, cx).map(Gated::unpassed);
    }
    // A lens whose offset is empty is deleted, its neighbours meeting across it, and the
    // rest offset; the offset must keep inside the lens's moved plane (the pin's
    // `empty_lens`, `crate::lens`).
    let mut budget = cx.budget();
    let found = crate::lens::empty(body, asks, &mut budget, cx)
        .inspect_err(|_| cx.scratch.note_unreported(budget.used()))?;
    let looked = budget.used();
    let step = |cx: &mut Cx<'_>| {
        let Some(lens) = found else {
            return extended_or_standing(look, own, asks, offsetting, cx);
        };
        let rest: Vec<(FaceId, Length)> = asks
            .iter()
            .copied()
            .filter(|&(f, _)| lens.cut.body.face(f).is_some())
            .collect();
        let mut made = joined(&lens.cut.body, own, &rest, offsetting, join, cx)?;
        // the check is on what the offset left, and told with it; the cut is with the look
        let Report { work: before, .. } = made.done.report;
        let mut left = cx.budget();
        left.record(before);
        let inside = lens.inside(body, &made.done, &mut left, cx);
        let read = left.used() - before;
        inside.inspect_err(|_| cx.scratch.note_unreported(read))?;
        made.done.report = made.done.report.plus_work(read);
        Ok(made.after(|done| lens.cut.kind().then(done)))
    };
    // on what the look left of the grant, and told with it
    let mut made = crate::shell::on_the_rest(looked, cx, step)
        .inspect_err(|_| cx.scratch.note_unreported(looked))?;
    made.done.report = made.done.report.plus_work(looked);
    Ok(made)
}

/// [`Join::Extend`] of `asks` with no lens in the way, a feature that stands over a moved round off first.
/// A refusal notes what was spent.
fn extended_or_standing(
    look: &mut Look<'_>,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    let mut budget = cx.budget();
    let made = extended_whole(look, own, asks, offsetting, &mut budget, cx);
    made.inspect_err(|_| cx.scratch.note_unreported(budget.used()))
}

/// [`extended_or_standing`] on `budget`, which a refusal has yet to note. What is read of the body for what
/// stands on a moved plane is known to the look for its plain holes.
fn extended_whole(
    look: &mut Look<'_>,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    let body = look.body;
    // The plain holes are read on nets where no geometry is promoted too.
    let mut nets = Look::of_nets(body, look.stop());
    let look = if cx.promotes() { look } else { &mut nets };
    // A feature standing on a moved plane over a round on it comes off, the plane moves
    // with its round following, and the feature goes back on, its underside moved with
    // the plane (the pin's #22810, `crate::standing`).
    let over = paid(cx, budget, |b| {
        crate::standing::over_moved_round(look, asks, b)
    })?;
    let step = |cx: &mut Cx<'_>| match over {
        Some((round, on, d)) => {
            let refuse = || crate::standing::refused(round);
            let extend = |b: &Brep, cx: &mut Cx<'_>| {
                crate::blends::extended(b, own, asks, offsetting, cx).map(|g| g.done)
            };
            crate::standing::without(body, &on.ok_or_else(refuse)?, d, cx, extend)?
                .map(Gated::unpassed)
                .ok_or_else(refuse)
        }
        None => extended_or_without_holes(look, own, asks, offsetting, cx),
    };
    if budget.used() == 0 {
        return step(cx);
    }
    let Gated { done, passed } = counted(budget, cx, step, |g| Some(&g.done.report))??;
    let done = settled(done, budget)?;
    Ok(Gated { done, passed })
}

/// [`crate::blends::extended`]. A move that refuses with a plain hole opening on a moved plane is made
/// again with the holes filled first and drilled again after; that failing too, the first refusal
/// stands (the pin's #24675 retry, `crate::holes`, `Owed::PinRetry`). The retry is handed what the first
/// left; each of its own drills and cuts still has all of that. A refusal notes what both spent.
fn extended_or_without_holes(
    look: &mut Look<'_>,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    let mut budget = cx.budget();
    let body = look.body;
    let first = counted(
        &mut budget,
        cx,
        |cx| crate::blends::extended(body, own, asks, offsetting, cx),
        |g| Some(&g.done.report),
    );
    let made = match first {
        Ok(Err(first)) => counted(
            &mut budget,
            cx,
            |cx| crate::holes::without_holes(look, own, asks, offsetting, first, cx),
            |d| Some(&d.report),
        )
        .and_then(|made| settled(made?, &mut budget))
        .map(Gated::unpassed),
        Ok(made) => made,
        Err(e) => Err(e),
    };
    made.inspect_err(|_| cx.scratch.note_unreported(budget.used()))
}

/// How far past its radius a ball is offset inward, when `refused` is a face's radius
/// collapsing and the body is a ball: every face on one sphere (the same centre and radius
/// within the intersection tolerance), solid on one side (so inside: the outside reaches infinity), and
/// every face asked at the same distance `d` leaving a cavity whose diameter `2 (r + d)` is
/// under the zone (row PF3362). The regularized offset is then empty at the resolution
/// (research 80 `OF10`): at `d = -r` the erosion is the centre alone, a set of no volume, so
/// `short` is zero, as for a block whose walls just meet; beyond it, `|d| - r`.
fn ball_reach(body: &Brep, asks: &[(FaceId, Length)], refused: &OffsetError) -> Option<f64> {
    let OffsetError::Faces(OffsetFacesError::Face {
        cause:
            OffsetSurfaceError::Collapses {
                part: crate::error::Part::Radius,
                ..
            },
        ..
    }) = refused
    else {
        return None;
    };
    let tol = body.resolution().xsect().mm();
    let d = asks.first()?.1.mm();
    if asks.len() != body.faces().len() || asks.iter().any(|&(_, a)| a.mm() != d) {
        return None;
    }
    let mut ball: Option<(Point3, f64)> = None;
    for face in body.faces() {
        let Surface::Sphere(s) = face.surface() else {
            return None;
        };
        if !asks.iter().any(|&(f, _)| f == face.id()) {
            return None;
        }
        let solid = |side| face.shell(side).region().is_solid();
        if solid(scx_brep::FaceSide::Front) == solid(scx_brep::FaceSide::Back) {
            return None;
        }
        let (c, r) = (s.frame().origin(), s.radius().mm());
        match ball {
            None => ball = Some((c, r)),
            Some((c0, r0)) if c.distance(c0) <= tol && (r - r0).abs() <= tol => {}
            Some(_) => return None,
        }
    }
    let (_, r) = ball?;
    // The cavity, a ball of radius `r + d` (exact on the given floats near `-d = r`, Sterbenz),
    // is thinner than the resolution where its diameter is under the zone (the coordinator's
    // 12-12 measure, row PF3362); at the zone it stays.
    (2.0 * (r + d) < body.resolution().zone().mm()).then(|| (-d - r).max(0.0))
}

/// Whether the face-by-face refusal is one the meridian section may settle: any refusal
/// of the offset's own making, not the input's (a face not asked rightly, another
/// document), a stop, the budget ([`OffsetError::spent`], in whatever it is wrapped) or a
/// defect, which the section would only hide.
const fn sectioned(e: &OffsetError) -> bool {
    match e {
        _ if e.spent() => false,
        OffsetError::Faces(OffsetFacesError::Face { .. })
        | OffsetError::Collapses { .. }
        | OffsetError::NoSolid
        | OffsetError::Unsupported(_)
        | OffsetError::WallsTouch { .. }
        | OffsetError::Round(_) => true,
        OffsetError::Local(l) => matches!(l, LocalError::Refused(_) | LocalError::Unsupported(_)),
        _ => false,
    }
}

/// [`Join::Extend`] on faces that touch no blend: the extended join, gated, with a refusal or
/// a crossing that a change of topology may cause offset again by winding number (module
/// docs, step 5). `rounds` are the asked faces that are rounds moved in place
/// ([`crate::moved_round`]), the only procedural faces let in. The work is the
/// replacement's plus the budget's, or the budget's alone when step 5 builds the body. With
/// it, the body its gate passed where the result is one ([`Gated`]).
pub(crate) fn extend_resolved(
    body: &Brep,
    asks: &[(FaceId, Length)],
    rounds: &[FaceId],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    let made = resolved(body, asks, rounds, offsetting, cx)?;
    // A step taken before the join, a band closed or a face landed, has a budget of its own.
    let mut whole = cx.budget();
    let report = &made.done.report;
    whole.record(report.work);
    within(&mut whole)?;
    Ok(made)
}

/// [`extend_resolved`], each step before the join on a budget of its own.
fn resolved(
    body: &Brep,
    asks: &[(FaceId, Length)],
    rounds: &[FaceId],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    // The work noted from here that no report carries is the join's ([`gated`]).
    let since = cx.scratch.unreported();
    kinds(body, asks, rounds)?;
    // A union can already have sewn the tip of a shelf into the
    // floor. Resume that sweep before trying to close a thin wall
    // beside the joint. There is no longer a gap to cross. Out of the
    // stock the walls run on with the end, which is the sweep as long
    // as they are square to it.
    if matches!(offsetting, Offsetting::Faces)
        && rounds.is_empty()
        && matches!(asks, [(_, d)] if d.mm().abs() > body.resolution().zone().mm())
    {
        let mut budget = cx.budget();
        let split = counted(
            &mut budget,
            cx,
            |cx| {
                let out = asks.iter().any(|(_, d)| d.mm() > 0.);
                crate::direct::shoulder::across_shelf(body, asks, out, cx)
            },
            |d| d.as_ref().map(|d| &d.report),
        )?;
        if let Some(done) = split? {
            return settled(done.kind(), &mut budget).map(Gated::passed);
        }
        cx.scratch.note_unreported(budget.used());
    }
    if matches!(offsetting, Offsetting::Faces)
        && rounds.is_empty()
        && let Some(done) = crate::direct::shoulder::pull_pair(body, asks, cx)?
    {
        return Ok(Gated::unpassed(done));
    }
    // What closes by its own walls on a body of planes is taken out first, and the rest makes its
    // move without it (row `PF9262`, `crate::gone`). A move that grows or shrinks the whole body is
    // the winding route's, in stages (row `PF8509`). Chosen from the input.
    if matches!(offsetting, Offsetting::Faces)
        && rounds.is_empty()
        && !crate::planar::grows(body, asks)
        && let Some(closed) = crate::gone::closed(body, asks, cx)?
    {
        let made = match closed.without {
            None => one_go(body, asks, (rounds, since), offsetting, cx)?,
            Some(pre) => {
                let rest: Vec<(FaceId, Length)> = asks
                    .iter()
                    .copied()
                    .filter(|&(f, d)| d.mm() != 0.0 && pre.body.face(f).is_some())
                    .collect();
                let mut made = if rest.is_empty() {
                    Gated::unpassed(pre)
                } else {
                    one_go(&pre.body, &rest, (rounds, since), offsetting, cx)?
                        .after(|done| pre.then(done))
                };
                let mut budget = cx.budget();
                let (done, stop) = (&made.done, cx.stop);
                let closed = crate::used_up::closures(body, asks, done, &mut budget, stop);
                cx.scratch.note_unreported(budget.used());
                made.done.report.closed = closed?;
                made
            }
        };
        crate::gone::left_over(body, &made.done, &closed.left, asks)?;
        return Ok(made);
    }
    one_go(body, asks, (rounds, since), offsetting, cx)
}

/// [`extend_resolved`] on a body from which nothing is to be taken out first. `since` is what the
/// scratch had unreported when the join began.
fn one_go(
    body: &Brep,
    asks: &[(FaceId, Length)],
    (rounds, since): (&[FaceId], u64),
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    // Past the floor of a hole in a moved face, or the top of a boss on it, the floor or top goes
    // along (rows `PF8476`, `PF8492`, `crate::planar::past_ends`). Chosen from the input: on a
    // body of planes alone, and the winding route makes it.
    if matches!(offsetting, Offsetting::Faces) && rounds.is_empty() {
        let mut budget = cx.budget();
        if let Some(with) = crate::planar::past_ends(body, asks, &mut budget, cx.stop)? {
            let changes = OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                faces: asks.iter().map(|a| a.0).collect(),
                cause: None,
            });
            let done = resolve(body, &with, changes, false, &mut budget, cx)?;
            let sent: Vec<(FaceId, f64)> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
            if crate::direct::along::loose(body, &sent, &done.body) {
                let faces = asks.iter().map(|a| a.0).collect();
                return Err(OffsetError::Local(
                    LocalRefusal::Move(MoveRefusal::PassesEnd { faces }).into(),
                ));
            }
            return Ok(Gated::unpassed(done));
        }
        cx.scratch.note_unreported(budget.used());
        // The same on a body with rounds, by the direct move's rule (row PF8500).
        if let Some(done) =
            crate::direct::along::along(body, asks, crate::direct::pull::Look::Noted, cx)?
        {
            return Ok(Gated::passed(done.kind()));
        }
    }
    // Planar ends pushed in past a face they become flush with cut their own footprints, by the
    // direct move's rule (row `PF7643`, `crate::direct::pull`), chosen by geometry before
    // anything is built. It ends on its own gate.
    if matches!(offsetting, Offsetting::Faces)
        && rounds.is_empty()
        && let Some(done) = crate::direct::pull::offset_past_flush(body, asks, cx)?
    {
        let mut done = done;
        let read = crate::direct::pull::none_hung_loose(body, asks, &done, cx)?;
        done.report = done.report.plus_work(read);
        return Ok(Gated::passed(done.kind()));
    }
    // The end of a blend round a cylinder, moved along the blend from the corner of a wall,
    // stops on the cylinder by the direct move's rule (row `PF9536`, `crate::direct::blend_end`).
    if matches!(offsetting, Offsetting::Faces)
        && rounds.is_empty()
        && let Some(done) = crate::direct::blend_end::offset(body, asks, cx)?
    {
        return Ok(Gated::passed(done.kind()));
    }
    // A face beside a moved plane that closes on the way is taken out first, and the move made
    // on the body without it (row `PF875`, `crate::passes`).
    // Where every moved plane lands on a face that stays, the move is made there, the faces
    // joined (`crate::passes::landing`).
    match crate::passes::squeezed(body, asks, cx)? {
        Some(crate::passes::Squeezed::Landed(mut done)) => {
            gate_told(&mut done, offsetting, cx)?;
            Ok(Gated::passed(done))
        }
        Some(crate::passes::Squeezed::Closed(pre)) => {
            // The planes that landed are gone; the rest move on.
            let rest: Vec<(FaceId, Length)> = asks
                .iter()
                .copied()
                .filter(|&(f, _)| pre.body.face(f).is_some())
                .collect();
            // The landing's warnings (a step under the resolution joined across,
            // `crate::passes`) stand with the rest of the move's.
            Ok(banded(&pre.body, &rest, offsetting, since, cx)?.after(|done| pre.then(done)))
        }
        None => banded(body, asks, offsetting, since, cx),
    }
}

/// [`gated`], where faces are offset and the rest kept, on the body less a band the move
/// closes on the way, which does not move itself (the pin's eliminated band, #25602,
/// [`crate::closes::without_band`]).
fn banded(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    since: u64,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    if !matches!(offsetting, Offsetting::Faces) {
        return gated(body, asks, offsetting, since, cx);
    }
    let Some(cut) = crate::closes::without_band(body, asks, cx)? else {
        return gated(body, asks, offsetting, since, cx);
    };
    Ok(gated(&cut.body, asks, offsetting, since, cx)?.after(|done| cut.then(done)))
}

/// [`extend_resolved`]'s join on `body` as it stands: extended, gated, and resolved by winding
/// number where refused. `since` is what the scratch had unreported when the join began: what it
/// grew by is counted here.
fn gated(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    since: u64,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    let mut budget = cx.budget();
    let made = gated_on(body, asks, offsetting, since, &mut budget, cx);
    // Out of budget or stopped, no report says what the steps made until then took.
    if made.as_ref().is_err_and(OffsetError::out_of_work) {
        cx.scratch.note_unreported(budget.used());
    }
    made
}

/// [`gated`] on `budget`. What a refusal here spent is noted where it is made; what running out or a stop
/// left is the caller's to note.
fn gated_on(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    since: u64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    // What a search or a step that built nothing cost is counted with what is built after it.
    budget
        .charge(cx.scratch.take_unreported(since))
        .map_err(|_| OffsetError::Exhausted)?;
    let faces = matches!(offsetting, Offsetting::Faces);
    // A wall passed whole that no route here leaves out right is named (row PF11257), and a face that lost a wall
    // beside it (row PF12109).
    // perf: each moved outline is read once more.
    let left = match (offsetting, moved_planes(body, asks)) {
        (Offsetting::Faces, Some(with)) => {
            let mut meter = Meter::new(budget, cx.stop);
            scx_local::none_left_behind(body, &with, &mut meter)
                .and_then(|()| scx_local::none_lost_beside(body, &with, &mut meter))
        }
        _ => Ok(()),
    };
    if let Err(e) = left {
        let halt = e.spent();
        let e = OffsetError::of_move(e);
        let e = match e {
            OffsetError::Local(e) if !halt => replaced(body, asks, e, budget),
            e => e,
        };
        if !e.out_of_work() {
            cx.scratch.note_unreported(budget.used());
        }
        return Err(e);
    }
    if faces {
        // The end of a notch or a rib that closes on its way goes through its own space
        // (`crate::tip::end`, row `PF10599`).
        let ended = cx.metered(budget, |cx| crate::tip::end::closed(body, asks, cx))?;
        if let Some(mut done) = ended {
            cx.metered(budget, |cx| gate_moved(&mut done.body, cx))?;
            return settled(done, budget).map(Gated::passed);
        }
    }
    let planar = faces && crate::planar::takes(body, asks);
    if faces && !planar {
        let swept = counted(
            budget,
            cx,
            |cx| swept(body, asks, cx),
            |d| d.as_ref().map(|d| &d.report),
        )?;
        if let Some(mut done) = swept? {
            cx.metered(budget, |cx| gate_moved(&mut done.body, cx))?;
            return settled(done, budget).map(Gated::passed);
        }
        // Both routes below run the face on along the slope such a wall ends on (row PF12109).
        // perf: the walls beside the moved faces are read once more.
        let mut meter = Meter::new(budget, cx.stop);
        match scx_local::passes::kept_on_a_slope(body, asks, &mut meter) {
            Ok(None) => {}
            Ok(Some(face)) => {
                cx.scratch.note_unreported(budget.used());
                return Err(OffsetError::Unsupported(
                    OffsetUnsupported::TopologyChanges {
                        faces: std::iter::once(face)
                            .chain(asks.iter().map(|a| a.0))
                            .collect(),
                        cause: Some(TopologyCause::Gap(scx_local::GapCause::FaceCloses { face })),
                    },
                ));
            }
            Err(e) => {
                let e = OffsetError::of_move(e);
                if !e.out_of_work() {
                    cx.scratch.note_unreported(budget.used());
                }
                return Err(e);
            }
        }
    }
    // A finite sloping shelf cuts the floor's rim. Extending its
    // old neighbours first may intersect nearly parallel supports
    // arbitrarily far outside the solid. Use the same planar winding
    // rule as for other known changes of topology, before building.
    if planar
        && asks.len() == 1
        && let Some(shelf) = crate::direct::shoulder::at_shelf(body, asks, cx, budget)?
    {
        let changes = OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            faces: vec![shelf.end],
            cause: None,
        });
        return resolve(body, asks, changes, false, budget, cx).map(Gated::unpassed);
    }
    // A strip of a wall that closes on the way takes a loop of a face with it. Each face drawn with the
    // loops it had is no shell's then, though none need cross another, and the move is made in stages: all
    // but the open faces go in by the wall, so what closes is gone for good (#2899). Chosen from the input. A
    // body that grows is never read so (`strips_close`).
    if one_distance_opened(asks, offsetting).is_some() {
        let closes = crate::planar::strips_close(body, asks, budget, cx.stop);
        if !matches!(closes, Ok(None)) {
            let made = closes.and_then(|_| {
                let refused = OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                    faces: asks.iter().map(|a| a.0).collect(),
                    cause: None,
                });
                resolve_by(body, asks, true, refused, budget, cx)
            });
            if made.as_ref().is_err_and(|e| !e.out_of_work()) {
                cx.scratch.note_unreported(budget.used());
            }
            return made.map(Gated::unpassed);
        }
    }
    let out = matches!(offsetting, Offsetting::Body { inset: false, .. });
    let done = match extended(body, asks, offsetting, RunOn::Kept, budget, cx) {
        Ok(done) => done,
        Err(refused) => {
            return resolve(body, asks, refused, out, budget, cx).map(Gated::unpassed);
        }
    };
    // A separate piece or a hollow that a curved face grows over or into goes with the space it
    // passed (the pin's `material_past_swallowed_skins`, #37791, row `PF9352`), as the direct
    // move has it. A hole grown into the material is the breakthrough's below; a body of planes
    // alone is the planar route's.
    let mut done = if matches!(offsetting, Offsetting::Faces)
        && crate::breakthrough::one_inward(asks).is_none()
        && !crate::planar::takes(body, asks)
    {
        scx_local::without_engulfed_on(body, done, budget, cx).map_err(OffsetError::of_move)?
    } else {
        done
    };
    let refused = if matches!(offsetting, Offsetting::Faces) {
        // A hole grown out through a non-neighbour is the filled body less the grown hole (the
        // pin's breakthrough merge, #32905), read on the stitched body before its gate. A body
        // of planes alone is the planar route's below, chosen from the input.
        let clear = if crate::breakthrough::one_inward(asks).is_none()
            || crate::planar::takes(body, asks)
        {
            BTreeSet::new()
        } else {
            let since = scx_check::pairs_since(&done.body, body);
            let read = cx.metered(budget, |cx| {
                crate::breakthrough::read(body, asks, &done, &since, cx)
            })?;
            match read {
                Read::Through(through) => {
                    let made = counted(
                        budget,
                        cx,
                        |cx| crate::breakthrough::opened(body, asks, &through, cx),
                        |d| Some(&d.report),
                    )?;
                    return settled(made?, budget).map(Gated::unpassed);
                }
                Read::Clear(clear) => clear,
            }
        };
        let gate = cx.metered(budget, |cx| {
            gate_keeping_contacts(body, &mut done.body, clear, cx)
        });
        let Err(e) = gate else {
            let done = crate::edges_meet::apart(body, done, budget, cx.stop)?;
            return settled(done, budget).map(Gated::passed);
        };
        e
    } else {
        match gate_one_loops(done, body, asks, offsetting, budget, cx) {
            Ok(done) => return settled(done, budget).map(Gated::passed),
            Err(e) => e,
        }
    };
    resolve(body, asks, refused, out, budget, cx).map(Gated::unpassed)
}

/// Runs `op` on what `budget` has left, and charges `budget` what it spent, once: what its meter
/// noted, and beyond that what its report and the steps in it that built nothing say
/// ([`Scratch::unreported`](scx_brep::op::Scratch::unreported), taken here), as
/// [`crate::direct::stage`] does. What a failure spent is only recorded: the error is still the
/// answer, and a route that goes on from it finds the budget spent at its first charge.
pub(crate) fn counted<T, E, K>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    op: impl FnOnce(&mut Cx<'_>) -> Result<T, E>,
    report: impl FnOnce(&T) -> Option<&Report<K>>,
) -> Result<Result<T, E>, OffsetError> {
    let (before, since) = (budget.used(), cx.scratch.unreported());
    let made = cx.metered(budget, op);
    let said = made.as_ref().ok().and_then(report).map_or(0, |r| r.work);
    let work = said.saturating_add(cx.scratch.take_unreported(since));
    let rest = work.saturating_sub(budget.used() - before);
    cx.scratch.note_charged(rest);
    budget.record(rest);
    if made.is_ok() {
        within(budget)?;
    }
    Ok(made)
}

/// [`OffsetError::Exhausted`] where the work recorded on `budget` is past its limit.
fn within(budget: &mut Budget) -> Result<(), OffsetError> {
    budget.charge(0).map_err(|_| OffsetError::Exhausted)
}

/// `done`, every step of which is on `budget`: its report says that work, which is within the
/// limit.
pub(crate) fn settled<K>(mut done: Done<K>, budget: &mut Budget) -> Result<Done<K>, OffsetError> {
    within(budget)?;
    done.report = Report {
        work: budget.used(),
        ..done.report
    };
    Ok(done)
}

/// The body less the space the flat faces `asks` sweep into it, where one passes through or
/// onto a face it is not beside: a pocket's floor past a bore, which would leave the bore
/// whole inside the pocket (the pin's `swept_face::settled`, #36456,
/// [`scx_local::moved_through`]). Called outside the planar route ([`crate::planar`]).
/// `None` where none does or the space would part the body or leave it
/// touching itself, which the join names or resolves.
fn swept(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    use scx_boolean::BooleanError;
    // Flat nets are read as the planes they are, as the local move reads them (row PF11257).
    // Those that are to stay nets go back on what is made.
    // perf: that reading, only where an asked face is a net.
    let net = |f| matches!(body.face(f).map(Face::surface), Some(Surface::Nurbs(_)));
    let mut budget = cx.budget();
    let nets = if asks.iter().any(|a| net(a.0)) {
        let nets = scx_local::NetsRead::of(body, &mut budget, cx);
        cx.scratch.note_unreported(budget.used());
        nets.map_err(OffsetError::of_move)?
    } else {
        None
    };
    let body = nets.as_ref().map_or(body, |n| &n.body);
    let Some(with) = moved_planes(body, asks) else {
        return Ok(None);
    };
    match scx_local::moved_through(body, &with, cx) {
        Ok(done) => {
            let Some(nets) = &nets else {
                return Ok(done);
            };
            let Some(done) = done else {
                return Ok(None);
            };
            let before = budget.used();
            let back = nets.back(done, &mut budget, cx);
            cx.scratch.note_unreported(budget.used() - before);
            back.map_err(OffsetError::of_move)
        }
        Err(LocalError::Stopped) => Err(OffsetError::Stopped),
        Err(LocalError::Boolean(BooleanError::Exhausted { .. })) => Err(OffsetError::Exhausted),
        // A body parted or left touching itself, or a face of the result whose loops touch: the
        // join resolves it or names the contact.
        Err(LocalError::Refused(
            LocalRefusal::Move(MoveRefusal::Separates { .. } | MoveRefusal::Touches { .. })
            | LocalRefusal::Replace(
                ReplaceRefusal::LoopsCross { .. } | ReplaceRefusal::LoopCrossesItself { .. },
            ),
        )) => Ok(None),
        Err(e) => Err(OffsetError::of_move(e)),
    }
}

/// The plane each of `asks` moves onto, where they are all plane faces with an outward side.
fn moved_planes(body: &Brep, asks: &[(FaceId, Length)]) -> Option<Vec<(FaceId, Surface)>> {
    asks.iter()
        .map(|&(f, d)| {
            let face = body.face(f)?;
            let Surface::Plane(p) = face.surface() else {
                return None;
            };
            let solid = |s| face.shell(s).region().is_solid();
            let out = match (
                solid(scx_brep::FaceSide::Front),
                solid(scx_brep::FaceSide::Back),
            ) {
                (false, true) => 1.0,
                (true, false) => -1.0,
                _ => return None,
            };
            let by = Affine::translation(p.frame().z().as_vec() * (out * d.mm()));
            Some((f, face.surface().transformed(&by).ok()?.0))
        })
        .collect()
}

/// The faces of `asks` offset and joined by [`Join::Extend`], not yet gated and never
/// resolved by winding number (the topology is kept or refused): the work in the report is
/// the replacement's plus the budget's. The rounded join's base (research 80 §6f), which
/// the pin has no operation for: read as faces offset ([`Offsetting::Faces`]).
pub(crate) fn extend(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    kinds(body, asks, &[])?;
    let mut budget = cx.budget();
    extended(
        body,
        asks,
        Offsetting::Faces,
        RunOn::CutAway,
        &mut budget,
        cx,
    )
}

/// Whether what a face runs on by, past an edge where its neighbour's offset parts from its own,
/// is in the result.
#[derive(Clone, Copy, PartialEq, Eq)]
enum RunOn {
    /// It is ([`Join::Extend`]): a turned wall goes straight there (row PF9013).
    Kept,
    /// It is not, where the rounded join rolls a tube along the edge: the tube's ball stands on
    /// the old edge, so it touches the wall's offset exactly where the wall ends, and the tube
    /// cuts the run-on away. A turned wall goes on as itself there: straight, its bend would
    /// jump on the contact itself. An edge the join rolls no tube along keeps what the faces run
    /// on by: one whose offsets do not part, or whose faces meet within
    /// [`SMOOTH`](crate::round::SMOOTH), where the two run-ons are short.
    CutAway,
}

/// Steps 1-3 on a budget the caller keeps (so step 5 charges the same one). Where a face's run-on was cut
/// back for them ([`crate::run_on_tip`]) and they are refused, the refusal names what the whole run-on lacks
/// ([`named`]).
fn extended(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    run_on: RunOn,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let mut whole = None;
    extended_noting(body, asks, offsetting, run_on, &mut whole, budget, cx)
        .map_err(|e| named(e, whole))
}

/// `e`, or `whole` where a run-on was cut back and `e` says that the body can't be made with the shorter one.
/// A stop, a spent budget and a defect are told as they are.
fn named(e: OffsetError, whole: Option<OffsetError>) -> OffsetError {
    match whole {
        Some(whole) if e.declines() && !e.out_of_work() => whole,
        _ => e,
    }
}

/// [`extended`], `whole` given the refusal of the first face whose run-on is cut back.
fn extended_noting(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    run_on: RunOn,
    whole: &mut Option<OffsetError>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    // Analytic faces read no aim and no budget (OF2's closed forms); a NURBS face's offset
    // stands on its certified net, fitted within the approximation tolerance (OF3n). An edge
    // is fitted out to its extension margin (PT80), the one growth.
    let aim = body.resolution().approx().mm();
    let done = replaced_on_nets(body, asks, offsetting, (run_on, aim), whole, budget, cx)?
        .map_err(|e| replaced(body, asks, e, budget))?;
    // A plane face whose loops now cross (an inner loop's wall moved past the outer loop's)
    // is rebuilt from the stretches that bound it, as the pin's `resolve_crossing_loops`
    // rebuilds its offset faces before the merge (`scx_local::resolve_crossing_loops`).
    let planes: BTreeSet<FaceId> = done
        .body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)) && f.loops().len() > 1)
        .map(Face::id)
        .collect();
    let moved: BTreeSet<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    let parted = counted(
        budget,
        cx,
        |cx| scx_local::resolve_crossing_loops(&done.body, &planes, &moved, cx),
        |r| r.as_ref().map(|r| &r.report),
    )?;
    let done: Done<scx_local::Replaced> =
        match parted.map_err(|e| replaced(body, asks, e, budget))? {
            Some(r) => done.then(r.kind()),
            None => done,
        };
    settled(done.kind(), budget)
}

/// [`gate`] on the extended join `done`, where a plane face of one loop the gate refuses
/// for its loop (a wall top whose loop runs out past a tab's moved side under an open face,
/// and back) is first rebuilt from the loops it closes into, the region it winds round the
/// other way kept as the cavity's floor turned over: the pin's one-loop arm of
/// `resolve_crossing_loops_of_face` on a whole body's offset by one distance (row PF4473,
/// [`scx_local::resolve_plane_loops_crossing_themselves`]), and gated again. The refusal may
/// name several faces (a pair whose loops cross, or a pair it cannot decide because one of
/// them is turned over whole, its loop winding round the other way): each plane face of one
/// loop among them, not open, is asked, once. Asked only of a face the gate refuses, so a
/// join the gate passes pays nothing for it. The gate's refusal stands where no face is
/// rebuilt.
fn gate_one_loops(
    mut done: Done<Offset>,
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let mut tried: BTreeSet<FaceId> = BTreeSet::new();
    loop {
        let refused = match cx.metered(budget, |cx| gate(&mut done.body, cx)) {
            Ok(()) => return Ok(done),
            Err(e) => e,
        };
        // The faces the gate names: a face whose loop crosses itself, or a pair it cannot
        // decide, of which one may be a face turned over whole (its loop winds round the
        // other way, so the pair's enclosure is not read).
        let faces = match &refused {
            OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces, .. }) => {
                faces.clone()
            }
            OffsetError::FacesUndecided { a, b, .. } => vec![*a, *b],
            _ => return Err(refused),
        };
        let Some((open, wall)) = one_distance_opened(asks, offsetting) else {
            return Err(refused);
        };
        let ask: BTreeSet<FaceId> = faces
            .iter()
            .copied()
            .filter(|&g| {
                done.body.face(g).is_some_and(|f| {
                    matches!(f.surface(), Surface::Plane(_))
                        && f.loops().len() == 1
                        && !open.contains(&g)
                })
            })
            .collect();
        if ask.is_empty() || !ask.iter().all(|&g| tried.insert(g)) {
            return Err(refused);
        }
        let cavity = scx_local::Cavity {
            original: body,
            open,
            wall,
        };
        let parted = counted(
            budget,
            cx,
            |cx| scx_local::resolve_plane_loops_crossing_themselves(&done.body, &ask, cavity, cx),
            |r| r.as_ref().map(|r| &r.report),
        )?;
        if let Some(r) = parted.map_err(|e| replaced(body, asks, e, budget))? {
            done = done.then(r.kind());
        } else {
            // A clockwise chain whose far side is no cavity: where an open face's neighbour
            // passes its plane, the region lies beyond the opening, and the offset is cut
            // there (the pin's `opening_cuts_again`, row PF4621).
            let cut = counted(
                budget,
                cx,
                |cx| scx_local::cut_past_opening(&done.body, cavity, cx),
                |r| r.as_ref().map(|r| &r.report),
            )?;
            match cut.map_err(|e| replaced(body, asks, e, budget))? {
                Some(r) => done = done.then(r.kind()),
                None => return Err(refused),
            }
        }
    }
}

/// For a whole body's offset ([`Offsetting::Body`]) by one distance: its open faces and the
/// wall (the distance, unsigned). `None` for faces offset (the pin's local operation, whose
/// unmerged one-loop face takes another route) and for asks of more than one distance (the
/// pin's offset is by one).
fn one_distance_opened<'a>(
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'a>,
) -> Option<(&'a BTreeSet<FaceId>, f64)> {
    let Offsetting::Body { open, .. } = offsetting else {
        return None;
    };
    let wall = asks.first()?.1.mm().abs();
    asks.iter()
        .all(|&(_, d)| d.mm().abs().to_bits() == wall.to_bits())
        .then_some((open, wall))
}

/// The replacement with every asked face on its offset's surface, NURBS faces on nets grown
/// by their extension margins ([`meet_surface`]).
///
/// **A carried edge's gap** (row PF3232). Where a smooth edge between two faces, one at least
/// on a net, is carried near-tangent ([`crate::stations::creases`]) and their offsets part
/// across it, each offset ends at its own side short of the other, and the carried edge, their
/// mean, runs in the gap between them, off both and outside their domains. Under the extended
/// join the faces' continuations fill that gap, as they fill a parting at a met edge
/// (`crate::margin`, "Where offsets part"): the sides of the two faces' boxes the edge lies on
/// are grown by the gap's width ([`crate::stations::gaps`]), so the offsets meet at the carried
/// edge. The gap is read from the source faces' moves alone, before any face is offset: decided
/// up front from the geometry, each face made once.
///
/// `whole` is given the refusal of the first face whose run-on is cut back ([`crate::meets::Ask`]).
fn replaced_on_nets(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    (run_on, aim): (RunOn, f64),
    whole: &mut Option<OffsetError>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Result<Done<scx_local::Replaced>, LocalError>, OffsetError> {
    let stop = cx.stop;
    let distances: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    let zone = body.resolution().zone().mm();
    // The nets' fits: certified for faces offset with the rest kept, whatever the proofs, as
    // the pin's local offset never samples a net (`offset_faces`); sampled under
    // `Proofs::Defer` only for a body offset whole (row PF2827), as the pin's shell and
    // thicken sample their sheets with "Certify geometry" off (`replace_implicit_offsets`).
    // Row PF3762: the certified fit is also the cheaper here, the sampled rule's twice the
    // largest sample asking about three times the spans of the forms' bound on a thread's
    // flank, and every later march walking them.
    // A revolution's meridian is the caller's in either case (row PF6906): the pin fits it by
    // samples in every mode (`Owed::FitWithin`), and certifying it was most of a local move.
    let proofs = if matches!(offsetting, Offsetting::Faces) {
        Proofs::Prove
    } else {
        cx.settings.proofs
    };
    // Revolutions first: offset on their own domain, their base is not continued (`meets`
    // module docs, "A revolution").
    let fits = MeetFits {
        aim,
        revolution: cx.settings.proofs,
        screw: proofs,
        straight: run_on == RunOn::Kept,
    };
    let mut revolved = offsets_by(body, asks, stop, |face, along| {
        meet_revolved(face, along, &distances, fits, zone, budget, stop)
    })
    .map_err(OffsetError::Faces)?
    .into_iter()
    .filter_map(|(face, _, _, meet)| Some((face, meet?)))
    .collect::<BTreeMap<FaceId, Meet>>();
    // The pin's fold test of each face first (row PF4465).
    folds_first(body, asks, &revolved, budget, stop).map_err(OffsetError::Faces)?;
    let ruled = continued_ruled(body, asks, &revolved, &distances, zone, budget, stop)
        .map_err(OffsetError::Faces)?;
    // perf: one more pass of the carried edges' stations (the moves only, no offset read) over
    // the edges between two moved faces one at least on a net (row PF3232).
    let alongs: BTreeMap<FaceId, f64> = offsets_by(body, asks, stop, |_, along| Ok(along))
        .map_err(OffsetError::Faces)?
        .into_iter()
        .map(|(f, _, along, _)| (f, along.mm()))
        .collect();
    let on_nets: BTreeSet<FaceId> = alongs
        .iter()
        .filter(|&(f, &along)| {
            along != 0.0
                && !revolved.contains_key(f)
                && body
                    .face(*f)
                    .is_some_and(|face| matches!(face.surface(), Surface::Nurbs(_)))
        })
        .map(|(&f, _)| f)
        .collect();
    let caps = crate::round_end::fixed_caps(body, &distances);
    let mut cap_rails: BTreeMap<EdgeId, Curve> = BTreeMap::new();
    let room = gap_room(
        body,
        &crate::stations::gaps(body, &alongs, &on_nets, budget, stop)?,
    );
    let made = offsets_by(body, asks, stop, |face, along| {
        if let Some(meet) = revolved.remove(&face.id()) {
            return Ok(meet);
        }
        let mut meet = meet_surface(
            face,
            along,
            &distances,
            (aim, proofs),
            (
                zone,
                ruled,
                room.get(&face.id()).copied().unwrap_or_default(),
            ),
            budget,
            stop,
        )?;
        if let Meet::Ask(ask) = &mut meet
            && let Some(cause) = ask.whole.take()
        {
            let face = face.id();
            whole.get_or_insert(OffsetError::Faces(OffsetFacesError::Face { face, cause }));
        }
        Ok(meet)
    })
    .map_err(OffsetError::Faces)?;
    let mut with: Vec<(FaceId, Surface)> = Vec::with_capacity(made.len());
    let mut alongs: BTreeMap<FaceId, f64> = BTreeMap::new();
    let mut undefined: BTreeMap<FaceId, Extent2d> = BTreeMap::new();
    let mut nets = false;
    let mut rounds: Vec<FaceId> = Vec::new();
    let mut rails: BTreeMap<EdgeId, Curve> = BTreeMap::new();
    let mut round_exacts: crate::stations::MovedRounds = BTreeMap::new();
    let mut exacts: BTreeMap<FaceId, Surface> = BTreeMap::new();
    let mut fits: BTreeMap<FaceId, scx_local::Fit> = BTreeMap::new();
    // The screw sweeps thread flanks' nets follow (row `PF4280`).
    let mut definitions: Vec<Arc<Procedural>> = Vec::new();
    // each such net's own gap from its screw sweep, part of its fit's bound (row `PF4481`)
    let mut lifts: BTreeMap<FaceId, f64> = BTreeMap::new();
    // the faces whose net is their own offset at the same `uv`, each with what its fit owes
    // (row `PF7043`)
    let mut same_uv: crate::smooth::SameUv = BTreeMap::new();
    // the faces whose nets are fitted once their creases are met (row PF5792): each one's
    // place in `with`, which holds its implicit offset till then
    let mut asked: Vec<(usize, FaceId, crate::meets::Ask)> = Vec::new();
    // each fitted face's bound. One past the body's aim once the face is replaced (a fit run past
    // its budget and fitted again, the pin's retry; or a net cut) is reported as the accuracy the
    // face is raised to, as the pin raises the face's tolerance (no record of the body carries a
    // net's distance from its exact offset)
    let mut fitted: Vec<(FaceId, f64)> = Vec::new();
    for (face, _, along, meet) in made {
        // A stand-in's distance from the exact offset: a net's, a revolution's, proved (row
        // PF2849) or a deferred fit's estimate marked so (rows PF2873, PF4296).
        let fit = meet.fit();
        if let Some(fit) = fit {
            fits.insert(face, fit);
        }
        alongs.insert(face, along.mm());
        match meet {
            Meet::Exact(s) => {
                nets |= matches!(s, Surface::Nurbs(_));
                with.push((face, s));
            }
            // A revolution's offset whose meridian fit was deferred (row PF2826): `fits` holds
            // the fit's estimate, marked deferred, only for the replacement and writes it on no
            // record of the body, so the face carries the note (settled by `offset_faces`, on
            // its first edge that owes no proof).
            Meet::Revolved {
                net,
                deferred,
                definition,
                same_uv: on_own,
                owed,
                ..
            } => {
                for o in owed {
                    cx.scratch.owe(o, Some(scx_brep::Entity::Face(face)));
                }
                nets |= matches!(net, Surface::Nurbs(_));
                if let (true, Some(fit)) = (on_own, fit) {
                    let owed = match fit {
                        scx_local::Fit::Proved(_) => None,
                        scx_local::Fit::Deferred { basis, .. } => Some(basis),
                    };
                    same_uv.insert(face, owed);
                }
                if let Some(p) = &definition {
                    lifts.insert(face, p.bound());
                }
                definitions.extend(definition);
                with.push((face, net));
                if deferred {
                    let _ = cx.defer_at(Owed::FitWithin, Some(scx_brep::Entity::Face(face)));
                }
            }
            Meet::Net {
                net,
                exact,
                bound,
                deferred,
                owed,
                ..
            } => {
                nets = true;
                fitted.push((face, bound));
                for o in owed {
                    cx.scratch.owe(o, Some(scx_brep::Entity::Face(face)));
                }
                // A net fitted under `Proofs::Defer` (row PF2827): its bound is an estimate,
                // in `fits` marked deferred (rows PF2873, PF4296), and the net is the face, so
                // no record of the body carries its distance from the exact offset. The face
                // carries the note (row PF2852), settled where `op::deferred` lists it.
                if deferred {
                    let _ = cx.defer_at(Owed::OffsetFit, Some(scx_brep::Entity::Face(face)));
                }
                with.push((face, net));
                exacts.insert(face, exact);
            }
            Meet::Ask(ask) => {
                nets = true;
                undefined.extend(ask.undefined.map(|cell| (face, cell)));
                exacts.insert(face, ask.implicit.clone());
                with.push((face, ask.implicit.clone()));
                asked.push((with.len() - 1, face, ask));
            }
            Meet::Round(round) => {
                nets = true;
                with.push((face, round.net));
                rails.extend(round.rails);
                round_exacts.insert(face, (round.exact, round.over));
                if !round.proved {
                    rounds.push(face);
                }
            }
            Meet::No(why) => {
                return Err(OffsetError::Unsupported(OffsetUnsupported::Net {
                    face,
                    why,
                }));
            }
        }
    }
    // A thread's end round asked with its land and not its cap stays on the cap (row
    // `PF4279`, `crate::round_end`): its offset moved along its axis, its edges with the cap
    // and the land given. Decided from the source body before any face was offset; a net
    // fitted after its creases are met is moved the same way.
    let mut shifts = BTreeMap::new();
    if !caps.is_empty() {
        for (face, s) in &mut with {
            let Some(fixed) = caps.get(face) else {
                continue;
            };
            let along = alongs.get(face).copied().unwrap_or(0.0);
            let (shift, edges) = crate::round_end::on_cap(body, *face, fixed, along)
                .ok_or_else(|| off_cap(*face))?;
            let moved = s.transformed(&shift).map_err(|_| off_cap(*face))?.0;
            if let Some(exact) = exacts.get_mut(face) {
                *exact = exact.transformed(&shift).map_err(|_| off_cap(*face))?.0;
            }
            *s = moved;
            same_uv.remove(face);
            shifts.insert(*face, shift);
            cap_rails.extend(edges);
        }
    }
    // Each face's section is sought over its box grown by its margin (row `PF4379`).
    // The thread separators and the nets' creases read the same margins for their
    // pairs of offset faces. Sample each source face just once for all three.
    let reaches: BTreeMap<FaceId, f64> = body
        .faces()
        .filter_map(|face| {
            Some((
                face.id(),
                crate::margin::extension_margin(face, &distances)?,
            ))
        })
        .collect();
    // A smooth vertex every face there moves away from alike goes to its image (row `PF6`).
    let mut images = crate::smooth::vertex_images(body, &alongs);
    // A crease between two faces on nets that turns tangent at an end is met on their exact
    // offsets, station by station, decided up front (row `PF1511`): near that end their nets
    // touch at a vanishing angle, and their section is known only to the nets' gap over it.
    // A crease between a face on a net and one whose offset is a closed form (a cone chamfer
    // beside a blend chamfer's net, #24797) is met the same way: the closed form is its own
    // exact offset. These meets read the exact offsets alone, so they are decided before any
    // net is fitted, on the faces' implicit offsets (row PF5792, the pin's order:
    // `close_loop_gap` decides a loop's gap on `create_offset_surface`'s offsets before
    // anything is approximated), and a crease that does not settle is refused here.
    let met = if nets {
        let closed: BTreeMap<FaceId, &Surface> = with
            .iter()
            .filter(|(f, s)| !exacts.contains_key(f) && s.is_analytic())
            .map(|(f, s)| (*f, s))
            .collect();
        let early: BTreeMap<FaceId, &Surface> = with.iter().map(|(f, s)| (*f, s)).collect();
        // The edges the steps after the fits may carry, and their ends, are left to them.
        let later = crate::smooth::carried_candidates(body, &alongs);
        let later_ends: BTreeSet<VertexId> = later
            .iter()
            .filter_map(|&e| body.edge(e))
            .flat_map(scx_brep::Edge::ends)
            .collect();
        crate::stations::creases(
            body,
            &alongs,
            (&exacts, &closed),
            (&reaches, &images),
            (
                &early,
                crate::stations::Pass::Early {
                    later: &later,
                    later_ends: &later_ends,
                },
            ),
            &cap_rails,
            aim,
            budget,
            stop,
        )?
    } else {
        BTreeMap::new()
    };
    // Each net fitted once, its creases met, over the box it was asked over: a box grown only
    // as far as the met creases reach would not hold a later corner on a side not met (row
    // PF5792, review 1218zzFK; shrinking it is row PF5793's).
    for (i, face, ask) in asked {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        let source = body
            .face(face)
            .ok_or(OffsetError::Faces(OffsetFacesError::NoFace { face }))?;
        let meet = ask
            .fit(source, (aim, proofs), budget, stop)
            .map_err(|cause| OffsetError::Faces(OffsetFacesError::Face { face, cause }))?;
        if let Some(fit) = meet.fit() {
            fits.insert(face, fit);
        }
        let Meet::Net {
            net,
            exact,
            bound,
            deferred,
            owed,
            ..
        } = meet
        else {
            let why = match meet {
                Meet::No(why) => why,
                _ => NetWhy::Uncertified,
            };
            return Err(OffsetError::Unsupported(OffsetUnsupported::Net {
                face,
                why,
            }));
        };
        // noted as a net met with the rest is (above)
        fitted.push((face, bound));
        for o in owed {
            cx.scratch.owe(o, Some(scx_brep::Entity::Face(face)));
        }
        if deferred {
            let _ = cx.defer_at(Owed::OffsetFit, Some(scx_brep::Entity::Face(face)));
        }
        let (net, exact) = match shifts.get(&face) {
            Some(shift) => (
                net.transformed(shift).map_err(|_| off_cap(face))?.0,
                exact.transformed(shift).map_err(|_| off_cap(face))?.0,
            ),
            None => (net, exact),
        };
        if let Some(slot) = with.get_mut(i) {
            slot.1 = net;
        }
        exacts.insert(face, exact);
    }
    // An edge between two faces tangent along it and moved alike is moved along their shared
    // normal, not met: their nets touch there and have no transverse section (row `PF81`).
    // So is one whose other face holds it moved (row `PF773`, [`crate::smooth::moved_edges`]).
    // A net's edges are read, and closed-form ones only between two faces whose offsets are
    // one surface (row `PF1431`, coplanar walls of a swept or extruded body).
    // So does an end of a near-tangent carried edge go to its moved end (row `PF2212`).
    let new: BTreeMap<FaceId, &Surface> = with.iter().map(|(f, s)| (*f, s)).collect();
    let (mut given, mut records) = crate::smooth::moved_edges(
        body,
        &alongs,
        (&new, &same_uv),
        cx.settings.proofs,
        budget,
        stop,
    );
    let moved: BTreeSet<EdgeId> = given.keys().copied().collect();
    given.extend(cap_rails);
    // An edge between two pieces of one screw flank goes to the flank's fixed meridian
    // (row `PF4481`, the pin's `extend_thread_separator`).
    // each fit's bound holds the net's gap from its screw sweep (`crate::meets`), taken apart
    // here; a deferred one is its sampled estimate
    let stored: BTreeMap<FaceId, crate::thread_separator::Stored> = fits
        .iter()
        .map(|(&f, fit)| {
            let (acc, deferred) = match *fit {
                scx_local::Fit::Proved(acc) => (acc, None),
                scx_local::Fit::Deferred { acc, basis } => (acc, Some(basis)),
            };
            let lift = lifts.get(&f).copied().unwrap_or(0.0);
            (
                f,
                crate::thread_separator::Stored {
                    fit: acc.length().mm(),
                    lift,
                    deferred,
                },
            )
        })
        .collect();
    for (e, (c, r)) in
        crate::thread_separator::separators(body, &alongs, &new, (&stored, &reaches), stop)
    {
        given.insert(e, c);
        records.insert(e, r);
    }
    crate::smooth::carried_end_images(
        body,
        (&given, &records, &moved),
        &new,
        &mut images,
        budget,
        stop,
    );
    // A chord a lens collapse left off its curved face moves with its plane (row `PF2667`).
    crate::coincident::off_chords(
        body,
        &alongs,
        &new,
        (&mut given, &mut records),
        budget,
        stop,
    );
    if !nets {
        return counted(
            budget,
            cx,
            |cx| {
                scx_local::replace_faces_opened(
                    body,
                    &with,
                    (given, records),
                    (fits, definitions, reaches, alongs),
                    images,
                    offsetting,
                    cx,
                )
            },
            |d| Some(&d.report),
        );
    }
    // A crease met before the fits is given; a crease left to the steps after them, or one the
    // steps since gave, is read now (row PF5792).
    let met: Vec<(EdgeId, crate::stations::Stations)> = met
        .into_iter()
        .filter(|(e, m)| !given.contains_key(e) && m.touch.is_none_or(|v| !images.contains_key(&v)))
        .map(|(e, m)| (e, m.stations))
        .collect();
    for (e, s) in &met {
        given.insert(*e, s.curve.clone());
    }
    // an edge along which a net runs smoothly into the face beside it is the net's own line
    // (row `PF13824`)
    let is_round = |f: FaceId| round_exacts.contains_key(&f);
    let joined = moved_round::joins(
        body,
        (is_round, moved_round::on_arcs),
        &given,
        (&new, &alongs),
        budget,
        stop,
    )?;
    rails.extend(joined.lines);
    // and their ends stand on them, not where another edge is found to cross the net there
    let ends = moved_round::line_ends(body, &rails, &new, budget, stop)?;
    let ends = ends.into_iter().map(|(v, p)| (v, (p, aim))).collect();
    crate::smooth::place_ends(body, ends, &new, &mut images, budget, stop);
    // the rails' records are measured once the body is made (`moved_round::recorded`)
    let rail_edges: BTreeSet<EdgeId> = rails.keys().copied().collect();
    given.extend(rails);
    // The rest are read off the nets: the carried edges, and the creases left to now.
    let closed: BTreeMap<FaceId, &Surface> = with
        .iter()
        .filter(|(f, s)| !exacts.contains_key(f) && s.is_analytic())
        .map(|(f, s)| (*f, s))
        .collect();
    let carried = crate::stations::creases(
        body,
        &alongs,
        (&exacts, &closed),
        (&reaches, &images),
        (&new, crate::stations::Pass::After),
        &given,
        aim,
        budget,
        stop,
    )?;
    // the creases met at stations owe their proof; a near-tangent carry's record is
    // measured at its stations (Sampled, `Owed::CreaseStations`), not proved
    let creases: Vec<(EdgeId, crate::stations::Stations)> = met
        .into_iter()
        .chain(carried.into_iter().map(|(e, m)| (e, m.stations)))
        .collect();
    let mitres = crate::stations::mitres(
        body,
        (&round_exacts, &closed),
        &images,
        &given,
        aim,
        budget,
        stop,
    )?;
    let creases: Vec<(EdgeId, crate::stations::Stations)> =
        creases.into_iter().chain(mitres).collect();
    let owed: Vec<EdgeId> = creases.iter().map(|(e, _)| *e).collect();
    for (e, s) in creases {
        records.insert(e, s.record);
        given.entry(e).or_insert(s.curve);
    }
    let mut made = counted(
        budget,
        cx,
        |cx| {
            scx_local::replace_faces_opened(
                body,
                &with,
                (given, records),
                (fits, definitions, reaches, alongs),
                images,
                offsetting,
                cx,
            )
        },
        |d| Some(&d.report),
    )?;
    if let Ok(done) = &mut made {
        // a face run on past its source to where its offset has turned back (row PF9117)
        for face in folds_past(
            (&done.body, &done.changes.faces),
            &with,
            &exacts,
            budget,
            stop,
        )? {
            cx.scratch
                .owe(Owed::FoldPast, Some(scx_brep::Entity::Face(face)));
        }
        // an edge decided at samples owes its proof whether or not a face beside it does
        let joined = moved_round::pieces(&joined.sampled, &done.changes.edges, budget, stop)?;
        if !rounds.is_empty() || !joined.is_empty() {
            let along = (&rail_edges, &joined);
            done.body = moved_round::recorded(&done.body, &rounds, along, aim, cx, budget)?;
        }
        // the creases met at stations keep their ids, written with their records
        for e in owed {
            if done.body.edge(e).is_some() {
                cx.scratch
                    .owe(Owed::CreaseStations, Some(scx_brep::Entity::Edge(e)));
            }
        }
        // a net folded past its face is cut to it (row PF9058)
        let cut = cut_past_folds((&done.body, &done.changes.faces), &with, budget, cx)?;
        // A net was cut back where it had no normal, and a face folds all the same: the cut did not do,
        // and the net is refused for what it was cut for (row PF12647).
        if let (false, Some((&face, &cell))) = (cut.folding.is_empty(), undefined.first_key_value())
        {
            let cause = crate::meets::no_normal(cell);
            return Err(OffsetError::Faces(OffsetFacesError::Face { face, cause }));
        }
        for (face, why) in cut.folding {
            done.report.warnings.push(scx_brep::op::Warning {
                entity: scx_brep::Entity::Face(face),
                kind: scx_brep::op::WarningKind::MarginFolds { why },
            });
        }
        if let Some(body) = cut.body {
            done.body = body;
        }
        // each face of the result whose net lies past the body's aim
        let accuracy = |x: f64| scx_num::units::Accuracy::new(Length::from_mm(x));
        let on = (&done.body, &done.changes.faces);
        for (face, bound) in fits_past(&fitted, on, &with, &cut.moved, aim) {
            if let (Some(before), Some(after)) = (accuracy(aim), accuracy(bound)) {
                let entity = scx_brep::Entity::Face(face);
                done.report.raised.push(scx_brep::op::Raise {
                    entity,
                    before,
                    after,
                });
                done.report.warnings.push(scx_brep::op::Warning {
                    entity,
                    kind: scx_brep::op::WarningKind::AccuracyRaised,
                });
            }
        }
    }
    Ok(made)
}

/// A thread's end round that does not stay on its cap ([`crate::round_end::on_cap`]).
const fn off_cap(face: FaceId) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::Net {
        face,
        why: NetWhy::OffCap,
    })
}

/// The room a carried edge's gap asks past the sides of the faces beside it
/// ([`replaced_on_nets`], row PF3232): for each edge of `gaps`, each of its two faces' sides
/// its use lies on, grown by the gap's width so that each offset reaches across the gap to the
/// other's end.
fn gap_room(body: &Brep, gaps: &BTreeMap<EdgeId, f64>) -> BTreeMap<FaceId, SideMargins> {
    let mut room: BTreeMap<FaceId, SideMargins> = BTreeMap::new();
    for (&e, &gap) in gaps {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        for u in edge.uses() {
            let face = u.face();
            let [a, b, c, d] = crate::margin::use_sides(face, e);
            let r = room.entry(face.id()).or_default();
            for (on, side) in [
                (a, &mut r.u_min),
                (b, &mut r.u_max),
                (c, &mut r.v_min),
                (d, &mut r.v_max),
            ] {
                if on {
                    *side = side.max(gap);
                }
            }
        }
    }
    room
}

/// Whether a local operation's error may come of walls moved past each other, which the winding
/// route makes: a refusal, an unsupported case, a finish that found a loop or a shell turned over,
/// or a face whose moved edges do not follow one another round its loop (a hole closed under
/// faces split along its ends' diagonals). That route takes only plane faces with straight edges,
/// with no pole or period to mistake, so a gap there is evidence that the moved loop may have
/// broken; it is no proof, as a pcurve exact in form still loses digits. The winding settles it
/// from the planes the body had, and its result is held to the same checks. Any other defect is
/// a fault of what was built.
fn moved_past(e: &LocalError) -> bool {
    match e {
        LocalError::Defect(LocalDefect::Finish(cause)) => matches!(
            cause,
            FinishCause::Geometry(GeometryCause::LoopOrientation { .. })
                | FinishCause::Orientation(OrientationCause::Inward { .. })
        ),
        LocalError::Defect(LocalDefect::Pcurves(cause)) => {
            matches!(cause, PcurveWriteError::LoopOpen { .. })
        }
        other => matches!(other.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
    }
}

/// A refusal that a change of topology may cause, offset again by winding number when the
/// body is all planes (module docs, step 5); any other refusal stands. A local operation that
/// was stopped, ran out or failed on a defect of its own refused nothing: its error is the answer
/// ([`moved_past`], row PF9764).
///
/// `out`: the asks wall a body outward ([`Offsetting::Body`]). Then what closes on the way is looked for
/// also where a face stands ([`crate::planar::in_stages`]).
pub(crate) fn resolve(
    body: &Brep,
    asks: &[(FaceId, Length)],
    refused: OffsetError,
    out: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    if !resolvable(&refused) {
        return Err(refused);
    }
    let every = crate::planar::in_stages(body, asks, out, budget, cx.stop)?;
    resolve_by(body, asks, every, refused, budget, cx)
}

/// Whether the winding is asked past the refusal `e` ([`resolve`]).
fn resolvable(e: &OffsetError) -> bool {
    e.changes_topology() || matches!(e, OffsetError::Local(e) if moved_past(e))
}

/// [`resolve`], in stages where something closes on the way with `every`.
fn resolve_by(
    body: &Brep,
    asks: &[(FaceId, Length)],
    every: bool,
    refused: OffsetError,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let changes = OffsetError::changes_topology;
    if !resolvable(&refused) {
        return Err(refused);
    }
    match planar_offset(body, asks, every.then_some(BETWEEN), budget, cx) {
        Ok(None) => Err(refused),
        // Refused as the winding path's own refusals are, below.
        Ok(Some(Planar::Closes { at })) => match staged(body, asks, at, BETWEEN, budget, cx) {
            Err(e) if changes(&e) && !changes(&refused) => Err(refused),
            other => other,
        },
        Ok(Some(Planar::Parts { at })) => crate::planar::folds::parted(body, asks, at, budget, cx),
        Ok(Some(Planar::Empty)) => Err(match convex_reach(body, asks, budget) {
            Ok(Some(Reach::Empty { short })) => OffsetError::Collapses { short },
            Ok(_) => OffsetError::NoSolid,
            Err(_) => OffsetError::Exhausted,
        }),
        Ok(Some(Planar::Solid(built))) => solid(body, asks, *built, budget, cx),
        Err(e) if crate::edges_meet::is(&e) => Err(e),
        // The winding path's own refusal hides no more telling cause.
        Err(e) if changes(&e) && !changes(&refused) => Err(refused),
        Err(e) => Err(e),
    }
}

/// [`offset_faces_by`] by winding number from the start, for a move read to change the topology before
/// anything is built.
///
/// # Errors
///
/// As [`resolve`]'s.
pub(crate) fn wound(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let changes = OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
        faces: asks.iter().map(|a| a.0).collect(),
        cause: None,
    });
    let mut budget = cx.budget();
    let done = resolve(body, asks, changes, false, &mut budget, cx)?;
    let picked: Vec<FaceId> = asks.iter().map(|a| a.0).collect();
    scx_local::without_cut_open(body, &picked, done, cx).map_err(OffsetError::of_move)
}

/// What the winding path built, gated and reported.
fn solid(
    body: &Brep,
    asks: &[(FaceId, Length)],
    made: crate::planar::Made,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let mut brep = made.body;
    cx.metered(budget, |cx| gate(&mut brep, cx))?;
    within(budget)?;
    let mut report = Report::empty(0);
    report.warnings = made.warnings;
    let mut done = Done::new(brep, made.changes, report);
    done.report.closed = crate::used_up::closures(body, asks, &done, budget, cx.stop)?;
    done.report = done.report.plus_work(budget.used());
    Ok(done)
}

/// The move `asks` made by winding number in stages, the first as far as its part `at`, where
/// something has closed that the raw offset would go on counting, and on from there on the body
/// without it (row `PF8509`, `planar/stages.rs`).
///
/// Every stage goes past a contact, or to one, so it advances. More stages than the body has faces
/// are refused.
///
/// perf: one more offset by winding number, with its gate, for each stage (1.3 times the instructions for
/// one split on a plate with 64 holes, twice for six holes that close in turn).
pub(crate) fn staged(
    body: &Brep,
    asks: &[(FaceId, Length)],
    at: f64,
    between: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let refuse = || {
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            faces: asks.iter().map(|a| a.0).collect(),
            cause: None,
        })
    };
    // A refusal of a stage names faces the caller does not have.
    let named = |e: OffsetError| if e.changes_topology() { refuse() } else { e };
    let part = |asks: &[(FaceId, Length)], k: f64| -> Vec<(FaceId, Length)> {
        let to = |&(f, d): &(FaceId, Length)| (f, Length::from_mm(d.mm() * k));
        asks.iter().map(to).collect()
    };
    let mut done: Option<Done<Offset>> = None;
    let (mut left, mut at) = (asks.to_vec(), Some(at));
    // Every stage is on the one budget, with the searches that found where to split it.
    for _ in 0..=body.faces().len() {
        let from = done.as_ref().map_or(body, |d| &d.body);
        let now = part(&left, at.unwrap_or(1.));
        let (made, roofs) =
            match planar_offset(from, &now, Some(between), budget, cx).map_err(named)? {
                Some(Planar::Closes { at: sooner }) if at.is_none() => {
                    at = Some(sooner);
                    continue;
                }
                Some(Planar::Solid(mut built)) => {
                    let roofs = core::mem::take(&mut built.roofs);
                    let made = solid(from, &now, *built, budget, cx).map_err(named)?;
                    (made, roofs)
                }
                Some(Planar::Empty) => return Err(OffsetError::NoSolid),
                Some(Planar::Closes { .. } | Planar::Parts { .. }) | None => return Err(refuse()),
            };
        let rest = match at {
            Some(k) => going_on(&made, &roofs, &part(&left, 1. - k)).ok_or_else(refuse)?,
            None => Vec::new(),
        };
        let all = match done {
            Some(before) => before.then(made),
            None => made,
        };
        if rest.is_empty() {
            return settled(all, budget);
        }
        (left, at, done) = (rest, None, Some(all));
    }
    Err(refuse())
}

/// What the faces of `done` still have to go, from what the faces they come from had, `left`.
/// `None` where faces that go on unlike came to lie on one plane: they are one face now, and the
/// rest of the move cannot part them.
///
/// `None` too where one of them is a roof this stage left under a wall a corner passed, named by the corner's edge in
/// `roofs` ([`crate::planar::Made`]): it is no face of the body as given, and goes neither by the wall nor stays.
fn going_on(
    done: &Done<Offset>,
    roofs: &BTreeSet<EdgeId>,
    left: &[(FaceId, Length)],
) -> Option<Vec<(FaceId, Length)>> {
    let left: BTreeMap<FaceId, Length> = left.iter().copied().collect();
    let mut rest = Vec::new();
    for face in done.body.faces() {
        let origins = done.changes.faces.origins(face.id());
        let mut origins = origins.into_iter().flat_map(|o| o.iter());
        if origins
            .clone()
            .any(|o| matches!(o, Origin::Edge(e) if roofs.contains(e)))
        {
            return None;
        }
        let mut far = origins.by_ref().map(|o| match o {
            Origin::Face(f) => left.get(f).map_or(0., |d| d.mm()),
            _ => 0.,
        });
        let first = far.next()?;
        if far.any(|d| d != first) {
            return None;
        }
        if first != 0. {
            rest.push((face.id(), Length::from_mm(first)));
        }
    }
    Some(rest)
}

/// No asked face and no neighbour across its edges is procedural but `rounds`: the general surface
/// intersection reads no procedural surface yet (`OF3n` as built).
fn kinds(body: &Brep, asks: &[(FaceId, Length)], rounds: &[FaceId]) -> Result<(), OffsetError> {
    for &(id, _) in asks {
        // A face not in the body is the face step's refusal.
        let Some(face) = body.face(id) else { continue };
        let mut near: BTreeSet<FaceId> = BTreeSet::from([id]);
        for u in face.uses() {
            near.extend(u.edge().fins().map(|f| f.face));
        }
        for f in near {
            if !rounds.contains(&f)
                && let Some(n) = body.face(f)
                && matches!(n.surface(), Surface::Procedural(_))
            {
                return Err(OffsetError::Unsupported(OffsetUnsupported::Kind {
                    face: f,
                    why: KindWhy::of(n.surface()),
                }));
            }
        }
    }
    Ok(())
}

/// The replacement's refusal as the offset's: a change of topology is first asked of the
/// reach.
pub(crate) fn replaced(
    body: &Brep,
    asks: &[(FaceId, Length)],
    e: LocalError,
    budget: &mut Budget,
) -> OffsetError {
    let unsupported = |u| OffsetError::Unsupported(u);
    match e {
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose {
            faces,
            cause,
        })) => match convex_reach(body, asks, budget) {
            Ok(Some(Reach::Empty { short })) => OffsetError::Collapses { short },
            Ok(_) => unsupported(OffsetUnsupported::TopologyChanges {
                faces,
                cause: Some(TopologyCause::Gap(cause)),
            }),
            Err(_) => OffsetError::Exhausted,
        },
        // A face's loop crossing itself on its new surface: the face parts there, a change of
        // topology (the pin's `crossing_loops` split, #25013), which a shell builds from its
        // regions (`crate::shell`).
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::LoopCrossesItself { face })) => {
            unsupported(OffsetUnsupported::TopologyChanges {
                faces: vec![face],
                cause: Some(TopologyCause::LoopCrossesItself { face }),
            })
        }
        LocalError::Unsupported(LocalCause::Replace(u)) => match u {
            ReplaceUnsupported::Procedural { face } => {
                let why = body
                    .face(face)
                    .map_or(KindWhy::Net, |n| KindWhy::of(n.surface()));
                unsupported(OffsetUnsupported::Kind { face, why })
            }
            // An edge's section that stalled or stayed unresolved, where its faces are proved
            // tangent at an end lying on a face not offset (row PF2409's slot loft, PF2941).
            ReplaceUnsupported::Section {
                edge,
                cause: cause @ (SsiError::Stalled { .. } | SsiError::Unresolved { .. }),
            } => match cause
                .at()
                .and_then(|failed| tangent_end_outside(body, asks, edge, failed))
            {
                Some(at) => OffsetError::TangentEndOutside { edge, at, cause },
                None => OffsetError::Local(LocalError::Unsupported(LocalCause::Replace(
                    ReplaceUnsupported::Section { edge, cause },
                ))),
            },
            other => OffsetError::Local(LocalError::Unsupported(LocalCause::Replace(other))),
        },
        LocalError::Stopped => OffsetError::Stopped,
        other => OffsetError::Local(other),
    }
}

/// Where edge `edge`'s two faces, both offset the same distance `d`, are proved tangent at an
/// end of it that lies on a plane face not offset (an open face of a shell, or one kept), with
/// a side of each face parted ([`Margins::parted`](crate::margin::Margins)), and the section
/// failed at `failed`, past that plane (off the material's side by more than the zone): that
/// end's point.
///
/// There the two offsets meet tangentially at the end's offset, which lies off both faces,
/// in their continuations past the face not offset: their section has a tangent contact
/// there, and the failure is in that continuation ([`OffsetError::TangentEndOutside`]). A
/// failure on the face side of the plane is another one, passed on as it is. Tangent is
/// [`scx_bodyq::convex_at`]'s proof that the faces' normals agree within `zone / |d|`, the
/// angle at which their offsets `d` away part by no more than the zone. Read only after the
/// section failed; `None` where any of it is not proved.
fn tangent_end_outside(
    body: &Brep,
    asks: &[(FaceId, Length)],
    edge: EdgeId,
    failed: Point3,
) -> Option<Point3> {
    let distances: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    let e = body.edge(edge)?;
    let faces: Vec<Face<'_>> = e.uses().map(scx_brep::Use::face).collect();
    let [fa, fb] = faces.as_slice() else {
        return None;
    };
    let (da, db) = (distances.get(&fa.id())?, distances.get(&fb.id())?);
    #[allow(clippy::float_cmp)] // the same asked offset, not a computed value
    if da != db || *da == 0.0 {
        return None;
    }
    let zone = body.resolution().zone().mm();
    let smooth = zone / da.abs();
    if !(smooth > 0.0 && smooth < core::f64::consts::FRAC_PI_2) {
        return None;
    }
    let parted = |f: &Face<'_>| {
        extension_margins(*f, &distances, zone).is_some_and(|m| m.parted.iter().any(|&p| p))
    };
    if !(parted(fa) && parted(fb)) {
        return None;
    }
    let (fa, fb) = (fa.id(), fb.id());
    [e.start(), e.end()].into_iter().find_map(|v| {
        // A plane face at the end other than the edge's own, not offset, with the failure
        // past it.
        let open = v.edges().any(|o| {
            o.uses().any(|u| {
                let f = u.face();
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let out = p.normal(Point2::new(0.0, 0.0)).as_vec() * outward_sign(f);
                f.id() != fa
                    && f.id() != fb
                    && distances.get(&f.id()).is_none_or(|&d| d == 0.0)
                    && (failed - p.frame().origin()).dot(out) > zone
            })
        });
        let tangent = matches!(
            scx_bodyq::convex_at(body, edge, v.id(), smooth),
            Ok(scx_bodyq::Convexity::Tangent)
        );
        (open && tangent).then(|| v.point())
    })
}

/// The result's faces have loops that do not cross, and no two faces of the body pass
/// through each other.
///
/// For a body made whole, a shell or a body offset whole. Where faces moved and the rest were kept
/// [`gate_moved`] is asked.
pub(crate) fn gate(body: &mut Brep, cx: &mut Cx<'_>) -> Result<(), OffsetError> {
    gated_pairs(body, Asked::All, cx)
}

/// [`gate`] on a body some faces of which moved, the rest kept: a loop that lies within another
/// or outside its face's outline is refused on every face ([`face_loops_hold`]), as a hole wholly
/// past another leaves it (row PF8428).
///
/// Not asked of a body made whole. The hollow that is grown past does not arise there, and the
/// loops of a shell's rim are the pairs' to settle, whose refusal the shell does not answer with
/// another construction.
pub(crate) fn gate_moved(body: &mut Brep, cx: &mut Cx<'_>) -> Result<(), OffsetError> {
    let mut budget = cx.budget();
    all_loops_hold(body, &mut budget, cx)?;
    charged_on(&mut budget, cx, |budget, stop| {
        no_edge_runs_back(body, budget, stop)
    })?;
    pairs_asked(body, Asked::All, &mut budget, cx)
}

/// The gate of a body made as `offsetting` says: [`gate_moved`] or [`gate`].
pub(crate) fn gate_as(
    body: &mut Brep,
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    if matches!(offsetting, Offsetting::Faces) {
        gate_moved(body, cx)
    } else {
        gate(body, cx)
    }
}

/// [`gate_as`] of the body of `done`, on what the work it reports left of the limit, and told in its report.
///
/// # Errors
///
/// The gate's; [`OffsetError::Exhausted`] where the work before and the gate's are past the limit. The gate's is
/// noted in the scratch then, as no report carries it.
pub(crate) fn gate_told<K>(
    done: &mut Done<K>,
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    let Report { work: before, .. } = done.report;
    let mut left = cx.budget();
    left.record(before);
    let held = cx
        .metered(&mut left, |cx| gate_as(&mut done.body, offsetting, cx))
        .and_then(|()| within(&mut left));
    let asked = left.used().saturating_sub(before);
    held.inspect_err(|_| cx.scratch.note_unreported(asked))?;
    done.report.extend(Report::empty(asked));
    Ok(())
}

/// [`gate`] on the faces' offset `body` of `input`, where a crossing the search finds between
/// two faces is a change of topology unless it is a contact `input` already records between
/// them, kept as it was ([`contact_kept`], t2 1221zzPK on PF6232). The crossing candidates
/// are all searched as [`gate`] searches them; only the verdict reconciles them with the
/// recorded contacts. The pairs `clear` are already proved not to cross.
pub(crate) fn gate_keeping_contacts(
    input: &Brep,
    body: &mut Brep,
    clear: BTreeSet<(FaceId, FaceId)>,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    let mut budget = cx.budget();
    all_loops_hold(body, &mut budget, cx)?;
    let mut met = prior_pairs_of(body, &mut budget, cx)?;
    met.extend(clear);
    cx.metered(&mut budget, |cx| {
        check_pairs(body, Asked::All, met, Some(input), cx)
    })
}

/// [`gate_keeping_contacts`] on what an edit of `input` could have changed (row PF6377, a
/// direct edit's local result): the loops of the faces it touched
/// ([`scx_check::faces_since`]) and the pairs with one of them (`since`,
/// [`scx_check::pairs_since`]).
/// A face or a pair the edit left as it was is `input`'s own, so it crosses only if it
/// crossed there, which this edit did not add (the pin's `failures_beyond` the input's,
/// `refuse_unsound`). Chosen from the records before any pair is asked.
///
/// Only a crossing found refuses. A pair the search cannot settle is no crossing and no proof
/// of none: the body stands, owing [`Owed::EditPairs`]. A search the caller's budget cut short
/// has not asked its question, so it ends the edit as [`OffsetError::Exhausted`]
/// ([`crossings`]). A plane face whose region the certified arithmetic cannot settle is left
/// to the full check, as a face the planar read does not take is. The pairs `clear` are
/// already proved not to cross, and [`crate::polygons::beside`] proves the ordinary pairs of
/// plane faces from their corners.
// perf: PF6377: the searches of the touched pairs, which the local edit alone did not pay for.
pub(crate) fn gate_since(
    input: &Brep,
    body: &mut Brep,
    since: &[(FaceId, FaceId)],
    clear: &BTreeSet<(FaceId, FaceId)>,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    let mut budget = cx.budget();
    charged_on(&mut budget, cx, |budget, stop| {
        let mut gaps = LeastGap::new(body);
        for f in scx_check::faces_since(body, input) {
            match face_loops_hold(&mut gaps, body, f, budget, stop)? {
                Loops::Undecided => {}
                read => loop_verdict(f, &read)?,
            }
        }
        Ok(())
    })?;
    let met = prior_pairs_of(body, &mut budget, cx)?;
    let reach = crate::polygons::reach(body);
    let pairs: BTreeSet<(FaceId, FaceId)> = since
        .iter()
        .copied()
        .filter(|p| !met.contains(p) && !clear.contains(p))
        .filter(|&(a, b)| !crate::polygons::beside(body, a, b, reach))
        .collect();
    let (crossing, open) = cx.metered(&mut budget, |cx| {
        crossings(body, Asked::Of(&pairs), BTreeSet::new(), Some(input), cx)
    })?;
    faces_verdict(&crossing, &[])?;
    cavities_hold(body, cx)?;
    owe_open(&open, body, cx);
    Ok(())
}

/// The search of the `pairs` of `body`, the stitched body of a move of `input`, on their own
/// ([`crate::breakthrough::read`]): the first that crosses, or those proved not to. A pair
/// [`prior_pairs`] decides is not asked and not returned.
///
/// A plane face the move brought to touch itself (a grown pocket's side on the moved side)
/// refuses here, as the gate refuses it, and is not opened: two faces on one plane meet over an
/// area and neither is past the other.
pub(crate) fn pairs_cross(
    input: &Brep,
    body: &Brep,
    mut pairs: BTreeSet<(FaceId, FaceId)>,
    cx: &mut Cx<'_>,
) -> Result<Read, OffsetError> {
    let mut budget = cx.budget();
    for met in prior_pairs_of(body, &mut budget, cx)? {
        pairs.remove(&met);
    }
    let (crossing, open) = cx.metered(&mut budget, |cx| {
        crossings(body, Asked::Of(&pairs), BTreeSet::new(), Some(input), cx)
    })?;
    if let Some(through) = crossing.iter().find_map(|f| match f {
        Finding::FacesCross { a, b, .. } => Some(vec![*a, *b]),
        _ => None,
    }) {
        charged_on(&mut budget, cx, |budget, stop| {
            let mut gaps = LeastGap::new(body);
            for f in scx_check::faces_since(body, input) {
                if let read @ Loops::Touch(_) = face_loops_hold(&mut gaps, body, f, budget, stop)? {
                    loop_verdict(f, &read)?;
                }
            }
            Ok(())
        })?;
        return Ok(Read::Through(through));
    }
    for (a, b) in open.iter().filter_map(left_open) {
        pairs.remove(&(a.min(b), a.max(b)));
    }
    Ok(Read::Clear(pairs))
}

/// The pair of faces `u` leaves open: whether they cross, a crease of theirs whose bends tie
/// (the pair is then not asked), or an intersection of theirs the intersector refused.
pub(crate) const fn left_open(u: &Undecided) -> Option<(FaceId, FaceId)> {
    match *u {
        Undecided::FacesCross { a, b, .. }
        | Undecided::SsiRefused { a, b, .. }
        | Undecided::FacesTangent { a, b, .. } => Some((a, b)),
        _ => None,
    }
}

/// Whether a pair of faces was left undecided, owed on `body` as a whole
/// ([`scx_brep::op::note_owed`]): recorded on no edge, whose accuracy the pair says nothing of.
fn owe_open(open: &[Undecided], body: &mut Brep, cx: &mut Cx<'_>) {
    if open.iter().any(|u| left_open(u).is_some()) {
        let mark = cx.scratch.owed_mark();
        cx.scratch.owe(Owed::EditPairs, None);
        // The operation's own settle warns of the body's notes.
        let _ = note_owed(body, cx.scratch, mark);
    }
}

/// [`gate`] on a body whose faces `kept` are carried over unchanged (surface and loops) from
/// an input already known to have no two faces passing through each other: every face's loops
/// are read, but a pair of two kept faces is not asked whether it crosses, since neither
/// changed (row `PF1445`: a shell's outer faces are its input's). A face proved a part of one of
/// the input's (row `PF7708`: an inward shell's rim, `shell::part_of_its_face`) is kept too:
/// it passes through no face that one does not. Nor is a pair of two faces
/// of `copied`, each the same by identity as a face of another body that passed [`gate`]
/// whole (row `PF2337`: a shell's cavity faces copied from its gated offset, `shell::unchanged`).
/// `copied` is asked for only once every face's loops hold, so a body the loops refuse pays
/// nothing for it. Chosen from the topology and identities before any pair is asked.
pub(crate) fn gate_new(
    body: &mut Brep,
    kept: &BTreeSet<FaceId>,
    copied: impl FnOnce(&Brep) -> BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    let mut budget = cx.budget();
    charged_on(&mut budget, cx, |budget, stop| {
        loops_hold(body, |gaps, f| flat_loops_hold(gaps, body, f, budget, stop))
    })?;
    let copied = copied(body);
    pairs_asked(body, Asked::New(kept, &copied), &mut budget, cx)
}

/// [`gate`] on a body some of whose pairs of faces its maker decided by construction before
/// building it (a thickened sheet's layers of one swept surface, the offsets meeting at a
/// tangent-ended crease, row `PF1465`): every face's loops are read, but a pair in `decided`
/// is not asked. Chosen before anything is asked.
pub(crate) fn gate_except(
    body: &mut Brep,
    decided: &BTreeSet<(FaceId, FaceId)>,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    gated_pairs(body, Asked::Except(decided), cx)
}

/// Which pairs of faces [`gated_pairs`] asks.
#[derive(Clone, Copy)]
enum Asked<'a> {
    /// Every pair whose boxes meet.
    All,
    /// Those not of two faces carried over unchanged from the input, nor of two copied
    /// unchanged from a gated body ([`gate_new`]).
    New(&'a BTreeSet<FaceId>, &'a BTreeSet<FaceId>),
    /// Those not decided by the maker ([`gate_except`]).
    Except(&'a BTreeSet<(FaceId, FaceId)>),
    /// Those named, each the lower id first ([`gate_since`]).
    Of(&'a BTreeSet<(FaceId, FaceId)>),
}

/// [`gate`], asking the pairs `asked` names.
fn gated_pairs(body: &mut Brep, asked: Asked<'_>, cx: &mut Cx<'_>) -> Result<(), OffsetError> {
    let mut budget = cx.budget();
    charged_on(&mut budget, cx, |budget, stop| {
        let left = left_unread(body, budget, stop)?;
        curved_loops_hold(body, &left, budget, stop)?;
        no_edge_runs_back(body, budget, stop)
    })?;
    pairs_asked(body, asked, &mut budget, cx)
}

/// No edge of a face runs back over the one before it in its loop ([`crate::runs_back`]).
fn no_edge_runs_back(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<(), OffsetError> {
    for face in body.faces() {
        if crate::runs_back::runs_back(face, body.resolution(), budget, stop)? {
            loop_verdict(face.id(), &Loops::Cross)?;
        }
    }
    Ok(())
}

/// Every face's loops hold as [`flat_loops_hold`] reads them; the faces it does not read, or not wholly:
/// those not on a plane, and one on a plane with another edge than a line or an arc.
fn left_unread<'b>(
    body: &'b Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Face<'b>>, OffsetError> {
    let mut gaps = LeastGap::new(body);
    let mut left = Vec::new();
    for f in body.faces() {
        let read = flat_loops_hold(&mut gaps, body, f, budget, stop)?;
        loop_verdict(f.id(), &read)?;
        if matches!(read, Loops::Unread) {
            left.push(f);
        }
    }
    Ok(left)
}

/// No two edges of a face of `faces`, those the planar read left, are proved to cross ([`loops_apart`]),
/// and none of its loops to lie outside its outline ([`scx_check::loops_unnested_paid`]). The faces of a
/// body offset whole keep their neighbours, and where one of them grows further than the face it stands
/// on, their common edge runs out over that face's other edges: a pipe on the side of a disc, over the
/// rounds of the disc's rims (issue 2622). The pairs of faces need not tell: the pipe's wall ends on the
/// surface of the disc's side, which runs on outside the rounds, so it stays clear of them.
// perf: issue 2622: the loops of each such face are read, and its edges searched in pairs where their
// boxes meet.
fn curved_loops_hold(
    body: &Brep,
    faces: &[Face<'_>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetError> {
    for &f in faces {
        crate::terms::pay(budget, stop, 1)?;
        // An edge that lies past another by no more than their accuracy is not proved to cross it,
        // but its loop is then proved to lie outside the outline.
        let read = match scx_check::loops_unnested_paid(f, budget, stop) {
            Ok(true) => Loops::Fail,
            Ok(false) => loops_apart(body, f, budget, stop)?,
            Err(scx_check::CheckError::Cancelled) => return Err(OffsetError::Stopped),
            Err(_) => return Err(OffsetError::Exhausted),
        };
        loop_verdict(f.id(), &read)?;
    }
    Ok(())
}

/// Check the result against the construction's remaining allowance.
/// Charge before reconstructing each planar region, including its holes.
pub(crate) fn gate_in(
    body: &mut Brep,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(), OffsetError> {
    let stop = cx.stop;
    let charge = |budget: &mut Budget, units| {
        if stop.is_set() {
            return Err(OffsetError::Stopped);
        }
        budget.charge(units).map_err(|_| OffsetError::Exhausted)
    };
    let before = budget.used();
    let met = loops_hold(body, |gaps, face| {
        charge(budget, 1)?;
        if matches!(face.surface(), Surface::Plane(_)) {
            for ring in face.loops() {
                let uses = u64::try_from(ring.uses().len()).map_err(|_| OffsetError::Exhausted)?;
                charge(budget, uses)?;
            }
        }
        face_loops_hold(gaps, body, face.id(), budget, stop)
    })
    .and_then(|()| prior_pairs(body, || charge(budget, 1)))
    .and_then(|mut met| {
        crate::abuts::past_ends(body, &mut met, &mut |n| charge(budget, n as u64))?;
        Ok(met)
    });
    cx.scratch.note_charged(budget.used() - before);
    let met = met?;
    cx.metered(budget, |cx| check_pairs(body, Asked::All, met, None, cx))
}

/// The gates' first half: every face's loops hold, as `read` reads them ([`flat_loops_hold`]
/// or [`face_loops_hold`]).
fn loops_hold(
    body: &Brep,
    mut read: impl FnMut(&mut LeastGap<'_>, Face<'_>) -> Result<Loops, OffsetError>,
) -> Result<(), OffsetError> {
    let mut gaps = LeastGap::new(body);
    for face in body.faces() {
        loop_verdict(face.id(), &read(&mut gaps, face)?)?;
    }
    Ok(())
}

/// [`loops_hold`] by [`face_loops_hold`], one budget over all the faces.
fn all_loops_hold(body: &Brep, budget: &mut Budget, cx: &mut Cx<'_>) -> Result<(), OffsetError> {
    charged_on(budget, cx, |budget, stop| {
        loops_hold(body, |gaps, f| {
            face_loops_hold(gaps, body, f.id(), budget, stop)
        })
    })
}

/// Runs `f` on a budget the caller goes on with, the work noted whichever way it ends.
fn charged_on<T>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Budget, &Stop) -> Result<T, OffsetError>,
) -> Result<T, OffsetError> {
    let before = budget.used();
    let made = f(budget, cx.stop);
    cx.scratch.note_charged(budget.used() - before);
    made
}

/// The refusal of plane face `face`, its loops read as `read`: loops that touch or cross, or
/// whose region is not settled.
fn loop_verdict(face: FaceId, read: &Loops) -> Result<(), OffsetError> {
    match read {
        Loops::Hold | Loops::Unread => Ok(()),
        Loops::Touch(contact) => Err(OffsetError::WallsTouch {
            face,
            contact: *contact,
        }),
        Loops::Fail | Loops::Undecided => Err(OffsetError::Unsupported(
            OffsetUnsupported::TopologyChanges {
                faces: vec![face],
                cause: None,
            },
        )),
        Loops::Cross => Err(OffsetError::Unsupported(
            OffsetUnsupported::TopologyChanges {
                faces: vec![face],
                cause: Some(TopologyCause::LoopCrossesItself { face }),
            },
        )),
    }
}

/// [`gate`]'s second half: no two faces of the pairs `asked` names pass through each other.
///
/// The decision site `GateLiftSampled` (row PF4905): under `Proofs::Sample`, on a body with a
/// costly use (`scx_check::lifts_by_samples`, decided up front), the pairs are asked with each
/// band's trim lifts read at the pin's trim samples (`scx_check::faces_cross_lifted`), and the
/// verdict is marked, the pairs beside a round moved in place left out
/// ([`sampled::beside_moved`]); the pin has no such gate (it checks the moved body at level 2, which
/// samples its trims). Prove and Defer, and every other body, ask them proved, as before.
fn pairs_asked(
    body: &mut Brep,
    asked: Asked<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    let met = prior_pairs_of(body, budget, cx)?;
    cx.metered(budget, |cx| check_pairs(body, asked, met, None, cx))
}

/// [`pairs_asked`] on the pairs `met` leaves to ask, a crossing found between two faces read
/// against the contacts `input` records where it is given ([`contact_kept`]); then the closed
/// cavities ([`cavities_hold`]). A body that passes with a pair left open owes it
/// ([`owe_open`], [`Owed::EditPairs`]; before row PF8936 it passed without a word).
fn check_pairs(
    body: &mut Brep,
    asked: Asked<'_>,
    met: BTreeSet<(FaceId, FaceId)>,
    input: Option<&Brep>,
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    let (crossing, undecided) = crossings(body, asked, met, input, cx)?;
    faces_verdict(&crossing, &undecided)?;
    cavities_hold(body, cx)?;
    owe_open(&undecided, body, cx);
    Ok(())
}

/// Every closed cavity of `body` stands in its material ([`crate::breakthrough::cavities_stand`],
/// row PF8428). One a moved face went wholly past is a change of topology that no pair of faces
/// shows; one whose place is not settled is refused as one.
fn cavities_hold(body: &Brep, cx: &mut Cx<'_>) -> Result<(), OffsetError> {
    let shell = match crate::breakthrough::cavities_stand(body, cx)? {
        Placed::Well => return Ok(()),
        Placed::Wrong(s) | Placed::Open(s) => s,
    };
    Err(OffsetError::Unsupported(
        OffsetUnsupported::TopologyChanges {
            faces: crate::breakthrough::face_of(body, shell)
                .into_iter()
                .collect(),
            cause: None,
        },
    ))
}

/// What the search of [`check_pairs`]'s pairs finds: the crossings, less the contacts `input`
/// records, and the pairs it leaves undecided.
///
/// The pairs of [`Asked::Of`] choose a construction or are owed, so a pair of them the
/// caller's budget left open ([`scx_check::Why::Exhausted`], not a search's own limit) ends
/// the call as [`OffsetError::Exhausted`] whatever the others gave (docs/01, "Budget and
/// `Stop`"): nothing is chosen, owed or searched again on it.
fn crossings(
    body: &Brep,
    asked: Asked<'_>,
    met: BTreeSet<(FaceId, FaceId)>,
    input: Option<&Brep>,
    cx: &mut Cx<'_>,
) -> Result<(Vec<Finding>, Vec<Undecided>), OffsetError> {
    // perf: SD106 (PF1677): with the pairs met at stations left out, #24797 y 45's shells build
    // at 21.5x the pin's op (3170 G against 148 G instructions), most of it this gate's other
    // pairs (a round's offset against a blend part's, about 50 s each).
    let within = |set: &BTreeSet<FaceId>, decided: &mut BTreeSet<(FaceId, FaceId)>| {
        for &a in set {
            decided.extend(set.iter().filter(|&&b| a < b).map(|&b| (a, b)));
        }
    };
    // The pairs left unasked beside `asked`'s own, decided before any pair is asked.
    let decided = match asked {
        _ if !met.is_empty() || matches!(asked, Asked::New(_, copied) if !copied.is_empty()) => {
            let mut decided = met;
            match asked {
                Asked::All | Asked::Of(_) => {}
                Asked::New(kept, copied) => {
                    within(kept, &mut decided);
                    within(copied, &mut decided);
                }
                Asked::Except(given) => decided.extend(given.iter().copied()),
            }
            Some(decided)
        }
        _ => None,
    };
    let unasked = |set: &BTreeSet<(FaceId, FaceId)>, a: FaceId, b: FaceId| {
        set.contains(&(a, b)) || set.contains(&(b, a))
    };
    // The pairs the sampled arm asks: the proved arm's, below, one by one.
    let keep = |a: FaceId, b: FaceId| match (&decided, asked) {
        (_, Asked::Of(pairs)) => pairs.contains(&(a, b)),
        (Some(d), _) | (None, Asked::Except(d)) => !unasked(d, a, b),
        (None, Asked::All) => true,
        (None, Asked::New(kept, _)) => !(kept.contains(&a) && kept.contains(&b)),
    };
    // The pairs beside a round moved in place that a look at points settles (`MovedRoundBeside`,
    // row PF8713), decided before any pair is asked. Pairs named one by one choose a
    // construction, and are all asked. A body with one has a NURBS face, whose lifts are read by
    // samples, so under Sample the arm that leaves these out is the one that runs.
    let beside = match asked {
        Asked::Of(_) => BTreeSet::new(),
        Asked::All | Asked::New(..) | Asked::Except(_) => {
            let looked = cx.fork_decision_when(
                DecisionSite::MovedRoundBeside,
                OnceCell::new(),
                |_, seen| {
                    let clear = moved_round::beside_moved(body, keep);
                    Ok::<_, OffsetError>(!seen.get_or_init(|| clear).is_empty())
                },
                |_, _| Ok(BTreeSet::new()),
                |_, lic, seen| sampled::left_unasked(lic, seen),
            )?;
            cx.settle(looked, None)
        }
    };
    let rest = |a: FaceId, b: FaceId| keep(a, b) && !unasked(&beside, a, b);
    let found = cx
        .fork_decision_when(
            DecisionSite::GateLiftSampled,
            (),
            |_, ()| Ok(scx_check::lifts_by_samples(body)),
            |cx, ()| match (&decided, asked) {
                (_, Asked::Of(pairs)) => scx_check::faces_cross_of(body, pairs, cx),
                (Some(d), _) | (None, Asked::Except(d)) => {
                    scx_check::faces_cross_except(body, d, cx)
                }
                (None, Asked::All) => scx_check::faces_cross(body, cx),
                (None, Asked::New(kept, _)) => scx_check::faces_cross_new(body, kept, cx),
            },
            |cx, lic, ()| sampled::faces_cross(lic, body, rest, cx),
        )
        .map_err(|e| match e {
            scx_check::CheckError::Cancelled => OffsetError::Stopped,
            _ => OffsetError::Exhausted,
        })?;
    let found = cx.settle(found, None);
    let cut = |u: &Undecided| {
        matches!(
            u,
            Undecided::FacesCross {
                why: scx_check::Why::Exhausted,
                ..
            }
        )
    };
    if matches!(asked, Asked::Of(_)) && found.undecided.iter().any(cut) {
        return Err(OffsetError::Exhausted);
    }
    let list = found
        .list
        .into_iter()
        .filter(|f| match (input, f) {
            (Some(input), Finding::FacesCross { a, b, witness, .. }) => {
                !contact_kept(input, body, *a, *b, *witness)
            }
            _ => true,
        })
        .collect();
    Ok((list, found.undecided))
}

/// Whether the crossing of faces `a` and `b` of `result` the gate found at `witness` is a
/// contact `input` records between them, kept as it was (t2 1221zzPK and 1221zzQD on
/// PF6232: option B, limited to preserving a recorded contact; 1221zzRA: through vertices
/// only). A contact made under the
/// reach that read a lens of two parallel walls as one touch (PF1179, before the zone rule)
/// is read by the zone rule as two crossings; where the offset leaves it as it was, it is not
/// a change of topology. It is read from the stored topology, not by a switch of the depth
/// rule, so a new, deepened, extended or unproved contact keeps the zone rule. Both ways
/// need the same pair: each face's surface the same as in `input` (a moved pin, an offset
/// wall, is a new contact), both cylinders whose axes are parallel; then
/// [`vertex_contact_kept`]: the walls pinch through vertices (the pin's `pinch_at`), no edge
/// between them. Walls that share an edge stay under the zone rule (t2 1221zzRA): a shared
/// edge kept as it was does not show that each generator's crossing was covered, as a trim
/// of one wall alone can change the crossing on the other generator.
///
/// Two faces of one body with no recorded contact, or one whose geometry moved, are asked by
/// the zone rule as any new pair is. A common transport (both faces moved alike) is not read
/// here: such a pair is asked as new.
pub fn contact_kept(input: &Brep, result: &Brep, a: FaceId, b: FaceId, witness: Point3) -> bool {
    let same = |f: FaceId| match (result.face(f), input.face(f)) {
        (Some(r), Some(i)) => (r.surface() == i.surface()).then(|| r.surface().clone()),
        _ => None,
    };
    let (Some(Surface::Cylinder(ca)), Some(Surface::Cylinder(cb))) = (same(a), same(b)) else {
        return false;
    };
    let (fa, fb) = (ca.frame(), cb.frame());
    let (za, zb) = (fa.z().as_vec(), fb.z().as_vec());
    if za.cross(zb).length() > 4.0 * f64::EPSILON {
        return false;
    }
    let walls = Walls {
        oa: fa.origin(),
        ob: fb.origin(),
        za,
        r1: ca.radius().mm(),
        r2: cb.radius().mm(),
    };
    if walls.d() <= 0.0 {
        return false;
    }
    vertex_contact_kept(input, result, a, b, &walls, witness)
}

/// Two parallel cylinder walls: their axes' points and common direction, and radii.
struct Walls {
    oa: Point3,
    ob: Point3,
    za: Vec3,
    r1: f64,
    r2: f64,
}

impl Walls {
    /// The distance of `p` from the axis through `o`.
    fn across(&self, p: Point3, o: Point3) -> f64 {
        let v = p - o;
        (v - self.za * v.dot(self.za)).length()
    }

    /// The axes' distance apart.
    fn d(&self) -> f64 {
        self.across(self.ob, self.oa)
    }

    /// The lens's depth: how far the walls pass into each other (or one inside the other).
    fn depth(&self) -> f64 {
        let d = self.d();
        (self.r1 + self.r2 - d).min(d - (self.r1 - self.r2).abs())
    }

    /// Whether `p` stands within `reach` of both walls.
    fn on_both(&self, p: Point3, reach: f64) -> bool {
        (self.across(p, self.oa) - self.r1).abs() <= reach
            && (self.across(p, self.ob) - self.r2).abs() <= reach
    }

    /// `p`'s place along the axes.
    fn along(&self, p: Point3) -> f64 {
        (p - self.oa).dot(self.za)
    }

    /// The rounding of reading points as far out as `pts` against the walls.
    fn err(&self, pts: &[Point3]) -> f64 {
        let far = [self.oa, self.ob]
            .iter()
            .chain(pts)
            .map(|q| q.to_vec().length())
            .fold(0.0, f64::max);
        32.0 * f64::EPSILON * (self.r1 + self.r2 + self.d() + far)
    }
}

/// The faces of `body` an edge at `v` has a fin on.
fn faces_at(body: &Brep, v: VertexId) -> BTreeSet<FaceId> {
    body.vertex(v).map_or_else(BTreeSet::new, |x| {
        x.edges().flat_map(|e| e.fins().map(|f| f.face)).collect()
    })
}

/// [`contact_kept`] through a pinch at vertices (t2 1221zzQD and 1221zzQS; the pin's
/// `pinch_at` and `walls_meet`, research 88): the walls share no edge, but `input` records
/// their contact at two vertices with edges on both walls, one at each end of one continuous
/// span. It is kept only where all of these hold, each end read under its own input vertex's
/// recorded accuracy (at least the zone), the original local allowance:
///
/// - no edge of `input` between the walls (walls that share an edge stay under the zone
///   rule; a fresh lens is cut along two);
/// - one continuous span on each generator: each wall, in `input` and in `result`, a whole
///   cylinder band between transverse end rims (its edges its seams and circles about its axis
///   at two levels), so the walls meet along the lens's two generators over one interval, the
///   bands' common span; a trim any other way is ambiguous and keeps the zone rule;
/// - the same two ends, ordered, with the same uses per wall: the vertices with edges on both
///   walls are the same two in `result` as in `input`, the lower end the lower in both, each at
///   its end of the span within its accuracy, and at each the edges on each wall, wall by
///   wall, are the same;
/// - each vertex of `result` (an end the offset moved stands at its foot) within its accuracy
///   of both walls, and the lens's depth within the lesser;
/// - no newly exposed interval: each end of `result`'s span against its own end of
///   `input`'s ([`ends_kept`]; here `[-0.14, -0.07]` in `[-0.14, 0]`); the cross-section is
///   constant, so no crossing is added past the recorded one;
/// - `witness` within the lesser accuracy of both walls and within `result`'s span.
fn vertex_contact_kept(
    input: &Brep,
    result: &Brep,
    a: FaceId,
    b: FaceId,
    walls: &Walls,
    witness: Point3,
) -> bool {
    let pinches = |body: &Brep| -> Vec<VertexId> {
        body.vertices()
            .map(scx_brep::Vertex::id)
            .filter(|&v| {
                let at = faces_at(body, v);
                at.contains(&a) && at.contains(&b)
            })
            .collect()
    };
    let common = input
        .edges()
        .any(|e| e.fins().any(|f| f.face == a) && e.fins().any(|f| f.face == b));
    if common {
        return false;
    }
    let ends = pinches(input);
    let [v0, v1] = ends[..] else {
        return false;
    };
    if pinches(result) != ends {
        return false;
    }
    let span = |body: &Brep| -> Option<(f64, f64)> {
        let (la, ha) = band(body, a, walls, walls.oa, walls.r1)?;
        let (lb, hb) = band(body, b, walls, walls.ob, walls.r2)?;
        Some((la.max(lb), ha.min(hb)))
    };
    let (Some(was), Some(now)) = (span(input), span(result)) else {
        return false;
    };
    let uses = |body: &Brep, v: VertexId, f: FaceId| -> BTreeSet<EdgeId> {
        body.vertex(v).map_or_else(BTreeSet::new, |x| {
            x.edges()
                .filter(|e| e.fins().any(|fin| fin.face == f))
                .map(scx_brep::Edge::id)
                .collect()
        })
    };
    let zone = input.resolution().zone().mm();
    // Each end: its place along the axes in `input` and `result`, and its allowance.
    let mut read = Vec::with_capacity(2);
    for v in [v0, v1] {
        let (Some(iv), Some(rv)) = (input.vertex(v), result.vertex(v)) else {
            return false;
        };
        if [a, b]
            .iter()
            .any(|&f| uses(input, v, f) != uses(result, v, f))
        {
            return false;
        }
        let Some(acc) = iv.accuracy().map(|r| r.acc.length().mm().max(zone)) else {
            return false;
        };
        let (old, new) = (iv.point(), rv.point());
        let allow = acc + walls.err(&[old, new, witness]);
        if !walls.on_both(new, allow) {
            return false;
        }
        read.push((walls.along(old), walls.along(new), allow));
    }
    read.sort_by(|x, y| x.0.total_cmp(&y.0));
    let [(s0, t0, k0), (s1, t1, k1)] = read[..] else {
        return false;
    };
    // The ends stand at their span's ends, ordered in both bodies.
    let at_ends = (s0 - was.0).abs() <= k0
        && (s1 - was.1).abs() <= k1
        && (t0 - now.0).abs() <= k0
        && (t1 - now.1).abs() <= k1
        && t0 < t1;
    let least = k0.min(k1);
    at_ends
        && walls.depth() <= least
        && ends_kept([(was.0, k0), (was.1, k1)], [now.0, now.1])
        && walls.on_both(witness, least)
        && within_ends([(now.0, k0), (now.1, k1)], walls.along(witness))
}

/// Whether a contact's span `now` along the axes lies within the recorded one, each end
/// against its own end of `was` widened by that end's own allowance: no interval newly
/// exposed past either end, and the span ordered (t2 1221zzQS).
fn ends_kept(was: [(f64, f64); 2], now: [f64; 2]) -> bool {
    let [(lo, k0), (hi, k1)] = was;
    lo < hi && now[0] < now[1] && now[0] >= lo - k0 && now[1] <= hi + k1
}

/// Whether `w` lies within the span `ends`, each end widened by its own allowance.
fn within_ends(ends: [(f64, f64); 2], w: f64) -> bool {
    let [(lo, k0), (hi, k1)] = ends;
    w >= lo - k0 && w <= hi + k1
}

/// The span along the axes of face `f`, a wall of `walls` about the axis through `o` of radius
/// `r`, where it is a whole cylinder band between transverse end rims: every edge of it a
/// seam (both its fins on `f`) or a circle of radius `r` about the axis, square to it, the
/// circles at two levels. `None` for any other trim.
fn band(body: &Brep, f: FaceId, walls: &Walls, o: Point3, r: f64) -> Option<(f64, f64)> {
    let face = body.face(f)?;
    let mut levels: Vec<f64> = Vec::new();
    for u in face.uses() {
        let e = body.edge(u.record().edge)?;
        if e.fins().all(|fin| fin.face == f) {
            continue;
        }
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = e.shape()
        else {
            return None;
        };
        let fr = c.frame();
        let centre = fr.origin();
        let err = walls.err(&[centre]);
        if fr.z().as_vec().cross(walls.za).length() > 4.0 * f64::EPSILON
            || walls.across(centre, o) > err
            || (c.radius().mm() - r).abs() > err
        {
            return None;
        }
        let at = walls.along(centre);
        if !levels.iter().any(|&l| (l - at).abs() <= err) {
            levels.push(at);
        }
    }
    let [l0, l1] = levels[..] else {
        return None;
    };
    Some((l0.min(l1), l0.max(l1)))
}

/// The sampled arms of the decision sites `GateLiftSampled` (row PF4905), the only way the
/// gate asks its pairs with trim lifts read at the pin's samples, and `MovedRoundBeside`.
mod sampled {
    use std::cell::OnceCell;
    use std::collections::BTreeSet;

    use scx_brep::op::Cx;
    use scx_brep::{Brep, FaceId};
    use scx_check::{CheckError, Findings};
    use scx_num::cert::{Licence, Unproved};

    use super::OffsetError;

    /// The pairs `clear` a look at points found clear, left unasked (`MovedRoundBeside`).
    #[allow(clippy::unnecessary_wraps)] // the fork's closure type
    pub(super) fn left_unasked(
        lic: &Licence<'_>,
        clear: OnceCell<BTreeSet<(FaceId, FaceId)>>,
    ) -> Result<Unproved<BTreeSet<(FaceId, FaceId)>>, OffsetError> {
        Ok(lic.unproved(clear.into_inner().unwrap_or_default()))
    }

    /// [`super::pairs_asked`]'s pairs that `keep` takes, asked with each costly use's lift read
    /// at the pin's trim samples (`scx_check::faces_cross_lifted`, the pin's
    /// `sampled_trim_gap`), none searched where the samples settle it.
    pub(super) fn faces_cross(
        lic: &Licence<'_>,
        body: &Brep,
        keep: impl Fn(FaceId, FaceId) -> bool,
        cx: &mut Cx<'_>,
    ) -> Result<Unproved<Findings>, CheckError> {
        scx_check::faces_cross_lifted(body, keep, lic, cx)
    }
}

/// The gate's verdict on what the crossing search found: the first pair found crossing is a
/// change of topology; with none found, the first pair left undecided is
/// [`OffsetError::FacesUndecided`], naming the pair and why the search could not settle it
/// (PF2490; it was [`OffsetError::Exhausted`] whatever the cause, though most causes spend no
/// budget). A pair left open any other way ([`left_open`]: an intersection refused, bends that
/// tie) is no verdict: the body stands and [`check_pairs`] owes it ([`owe_open`], row PF8936).
fn faces_verdict(list: &[Finding], undecided: &[Undecided]) -> Result<(), OffsetError> {
    for finding in list {
        if let Finding::FacesCross { a, b, .. } = finding {
            return Err(OffsetError::Unsupported(
                OffsetUnsupported::TopologyChanges {
                    faces: vec![*a, *b],
                    cause: None,
                },
            ));
        }
    }
    match undecided.iter().find_map(|u| match u {
        Undecided::FacesCross { a, b, why, .. } => Some((*a, *b, *why)),
        _ => None,
    }) {
        Some((a, b, why)) => Err(OffsetError::FacesUndecided { a, b, why }),
        None => Ok(()),
    }
}

/// The pairs of faces of `body` that meet along an edge the offset met at stations
/// ([`crate::stations::creases`]: a crease turning tangent at an end, met on the faces' exact
/// offsets, or a smooth edge carried), each the lower id first: decided by that construction
/// and not asked by the gate (row `PF1677`), as the thickened sheet's tangent-ended creases
/// are (row `PF1465`, [`gate_except`]). The faces meet along the station meet, which is the
/// pair's evidence that they meet nowhere else near the edge; that is sampled, not proved, and
/// the edge already owes `Owed::CreaseStations` (its record says so, which is how such an edge
/// is known here, in the offset's body and in the shell's copy of it alike). The pin asks no
/// such pair: its replacement (`OffsetExecutive`) meets the crease and its gate intersects no
/// two offsets across an edge they share. Near a tangent end the two offsets lie within the
/// coincidence of each other along the edge, and the crossing search can neither find a
/// crossing nor settle within the allowance there (#24797 y 45: two pairs undecided after
/// about 200 s each). Chosen from the body's records before anything is asked.
fn met_at_stations(basis: Basis) -> bool {
    matches!(
        basis.lead(),
        Basis::Sampled {
            owed: Owed::CreaseStations
        }
    )
}

/// The pairs of faces of `body` that meet along an edge the replacement cut in closed form
/// from a screw wall's definition (a thread's offset flank against a cylinder,
/// `Owed::ScrewCylinderSampled`, row `PF4280`), each the lower id first: decided by that
/// construction and not asked by the gate. The section is the wall's net cut by the whole
/// cylinder over both faces' extents, every crossing of the profile with the radius found
/// and each one's row of the net taken whole, so the faces meet along those rows and nowhere
/// else: the section is the pair's whole meeting, by construction. Only the sampled arm of
/// that site builds such an edge (its record says so), so under Prove no pair is left out
/// here and the gate asks every one. Under Sample the pair's crossing is owed
/// (`Owed::CrossPairs`) as the per-feature check owes the pairs it leaves unasked; the
/// caller's check of the result asks it, as every pair with a face the feature made. The pin
/// asks no such pair: its gate intersects no two faces across an edge its sections made.
// perf: PF4280: under Sample the gate's Cylinder x net pairs of a thread's offset were 96% of
// the op (about 1 s each) once the section was cut in closed form.
fn met_in_closed_form(basis: Basis) -> bool {
    matches!(
        basis.lead(),
        Basis::Decided {
            owed: Owed::ScrewCylinderSampled
        }
    )
}

/// [`prior_pairs`], and the pairs proved from the faces themselves, a net wholly past the end of a
/// wall ([`crate::abuts`]). The proof is charged to `budget`, the one the pairs left to ask are then
/// searched on: the two are one step of the operation, and together stay within its limit.
fn prior_pairs_of(
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<(FaceId, FaceId)>, OffsetError> {
    charged_on(budget, cx, |budget, stop| {
        let ended = || stop.check().map_err(|_| OffsetError::Stopped);
        let mut met = prior_pairs(body, ended)?;
        crate::abuts::past_ends(body, &mut met, &mut |n| {
            ended()?;
            budget.charge(n as u64).map_err(|_| OffsetError::Exhausted)
        })?;
        Ok(met)
    })
}

/// A single pass finds both kinds of pairs the gate can omit by their record.
/// Visit even the edges without accuracy records. A seam or an
/// edge without exactly two incident faces decides no pair.
fn prior_pairs(
    body: &Brep,
    mut visit: impl FnMut() -> Result<(), OffsetError>,
) -> Result<BTreeSet<(FaceId, FaceId)>, OffsetError> {
    let mut met = BTreeSet::new();
    for edge in body.edges() {
        visit()?;
        if !edge
            .accuracy()
            .is_some_and(|r| met_at_stations(r.basis) || met_in_closed_form(r.basis))
        {
            continue;
        }
        let mut faces = edge.fins().map(|fin| fin.face);
        if let (Some(a), Some(b), None) = (faces.next(), faces.next(), faces.next())
            && a != b
        {
            met.insert((a.min(b), a.max(b)));
        }
    }
    Ok(met)
}

/// What the planar read makes of a face's loops ([`face_loops_hold`]).
enum Loops {
    /// They make a region, or the face is left to the full check.
    Hold,
    /// The planar read does not take the face, or not all of it: the edges of a net in a plane are only
    /// held against each other. Nothing else is said against it ([`flat_loops_hold`]).
    Unread,
    /// Two loops (or the one loop of a face of one) touch without crossing, away from the
    /// vertices they share, or run along one another: the pin's `walls_touch`
    /// (`cut_at_crossings_refusing_touch`, solidcore#1442).
    Touch(WallContact),
    /// They cross, or lie one within the other or outside the outline.
    Fail,
    /// Two edges are proved to cross, or to run along one another, on a face not read in its plane.
    Cross,
    /// The certified arithmetic cannot settle the region.
    Undecided,
}

/// [`plane_loops_hold`], and any other face, or a plane one with another edge than a line or an
/// arc, is asked in space: whether a loop is proved to lie within another hole or outside the outline
/// ([`scx_check::loops_unnested`]), or two edges to cross ([`scx_check::loops_crossed`], row `PF9715`). Walls
/// whose loops cross need not cross themselves: a boss on a side that is cut back beside it meets the
/// side's new edge at a point.
// perf: PF9715: the edges of a face not read in its plane are searched in pairs where their boxes meet.
///
/// Those pairs take their work from `budget` and poll `stop`; one pair not told in its own share is left to the full check.
fn face_loops_hold(
    gaps: &mut LeastGap<'_>,
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Loops, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(Loops::Hold);
    };
    if in_plane(face).is_some() {
        return plane_loops_hold(gaps, body, f, budget, stop);
    }
    if scx_check::loops_unnested(face) {
        return Ok(Loops::Fail);
    }
    match loops_apart(body, face, budget, stop)? {
        Loops::Hold => flat_net_loops_hold(body, face, budget, stop),
        crossed => Ok(crossed),
    }
}

/// Whether two edges of `face` with no vertex in common are proved to cross or to run along one another
/// ([`scx_check::loops_crossed`], row `PF9715`), whatever the face's surface.
fn loops_apart(
    body: &Brep,
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Loops, OffsetError> {
    match scx_check::loops_crossed(body, face, budget, stop) {
        Ok(Some(_)) => Ok(Loops::Cross),
        Ok(None) => Ok(Loops::Hold),
        Err(scx_check::CheckError::Cancelled) => Err(OffsetError::Stopped),
        Err(_) => Err(OffsetError::Exhausted),
    }
}

/// [`plane_loops_hold`] for a face on a net that lies in a plane, which the reading in the plane's
/// coordinates does not take: whether two of its edges touch or run along one another. The walls they
/// come from meet there as those of a stored plane do (row `PF11450`: a bore as far from a side as twice
/// the wall, on nets). Any other face holds.
// perf: a net's control points, the corners first, and pairs of edges where their boxes meet.
fn flat_net_loops_hold(
    body: &Brep,
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Loops, OffsetError> {
    let Surface::Nurbs(net) = face.surface() else {
        return Ok(Loops::Hold);
    };
    let zone = body.resolution().zone().mm();
    let over = net.domain();
    let (low, high) = (over.min(), over.max());
    let s = face.surface();
    let mid = over.mid();
    crate::between::read(budget, 5, stop)?;
    let at = s.point(mid);
    let Some(n) = s.normal(mid, [Approach::Above; 2]) else {
        return Ok(Loops::Hold);
    };
    let n = n.as_vec();
    let corners = [
        low,
        high,
        Point2::new(low.x, high.y),
        Point2::new(high.x, low.y),
    ];
    if corners
        .map(|uv| (s.point(uv) - at).dot(n).abs())
        .into_iter()
        .any(|d| d > zone)
    {
        return Ok(Loops::Hold);
    }
    let whole = [Ivl::new(low.x, high.x), Ivl::new(low.y, high.y)];
    // (a block of control points, 1024 at most, at a time)
    let flat = scx_surface::net_on_plane_by(s, whole, (at, n), zone, |n| {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(n).map_err(|_| OffsetError::Exhausted)
    })?;
    if !flat {
        return Ok(Loops::Hold);
    }
    match scx_check::loops_touching(body, face, budget, stop) {
        Ok(None) => Ok(Loops::Hold),
        // as crossing loops on a stored plane
        Ok(Some((_, scx_check::LoopTouch::Crossing))) => Ok(Loops::Fail),
        Ok(Some((_, scx_check::LoopTouch::AtPoint))) => Ok(Loops::Touch(WallContact::Touch)),
        Ok(Some((_, scx_check::LoopTouch::Along))) => Ok(Loops::Touch(WallContact::RunAlong)),
        Err(scx_check::CheckError::Cancelled) => Err(OffsetError::Stopped),
        Err(_) => Err(OffsetError::Exhausted),
    }
}

/// [`plane_loops_hold`] of a face on a plane, [`flat_net_loops_hold`] of one on a net.
fn flat_loops_hold(
    gaps: &mut LeastGap<'_>,
    body: &Brep,
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Loops, OffsetError> {
    match face.surface() {
        Surface::Nurbs(_) => Ok(match flat_net_loops_hold(body, face, budget, stop)? {
            Loops::Hold => Loops::Unread,
            told => told,
        }),
        _ => plane_loops_hold(gaps, body, face.id(), budget, stop),
    }
}

/// The loops of a face on a plane in the plane's own coordinates, where every edge is a line or
/// an arc.
fn in_plane(face: Face<'_>) -> Option<Vec<Vec<Segment>>> {
    let Surface::Plane(pl) = face.surface() else {
        return None;
    };
    let fr = pl.frame();
    plane_loops(face, fr.origin(), fr.x().as_vec(), fr.y().as_vec())
}

/// Whether the loops of face `f`, if it lies on a plane, make a region in the plane's own
/// coordinates (lines, arcs and circles; a face with another edge is left to the full
/// check). A region the planar read cannot decide is not taken as one. Loops that touch at a
/// vertex, as below two pins that touch along an edge (#25285), are judged there as the
/// replacement judges them ([`touching_loops_hold`]). Loops that touch anywhere else bound
/// no face there, as the pin refuses them, by how they meet ([`contact_of`]).
fn plane_loops_hold(
    gaps: &mut LeastGap<'_>,
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Loops, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(Loops::Hold);
    };
    let Some(loops) = in_plane(face) else {
        return Ok(Loops::Unread);
    };
    if loops.is_empty() {
        return Ok(Loops::Hold);
    }
    let one = loops.len() == 1;
    let segs = |mut loops: Vec<Vec<Segment>>| (loops.remove(0), loops);
    let (outer, holes) = segs(loops);
    let res = body.resolution();
    if one && crate::polygons::convex_ring(&outer, res.zone().mm()) {
        return Ok(Loops::Hold);
    }
    let read = gaps.bounds(face, (outer, holes), &mut Meter::new(budget, stop));
    let read = read.map_err(OffsetError::of_read)?;
    if read.is_ok() || touching_loops_hold(body, f) == Some(true) {
        return Ok(Loops::Hold);
    }
    let neither = match read {
        Err(PlanarError::Undecided { .. }) => Loops::Undecided,
        _ => Loops::Fail,
    };
    // Read again (the region took them): only a face refused comes here.
    let Some((outer, loops)) = in_plane(face).map(segs) else {
        return Ok(Loops::Fail);
    };
    // A touch is named before any crossing, as the pin refuses it before cutting at them.
    let seg = |r: SegmentRef| match r.in_loop {
        LoopId::Outer => outer.get(r.segment),
        LoopId::Hole(i) => loops.get(i).and_then(|l| l.get(r.segment)),
    };
    let Ok(pairs) = touching_pairs(outer.clone(), loops.clone(), res) else {
        return Ok(Loops::Fail);
    };
    let tol = res.zone().mm();
    let next = |r: SegmentRef, by: isize| {
        let l = match r.in_loop {
            LoopId::Outer => &outer,
            LoopId::Hole(i) => loops.get(i)?,
        };
        let n = isize::try_from(l.len()).ok()?;
        let i = isize::try_from(r.segment).ok()?;
        l.get(usize::try_from((i + by).rem_euclid(n)).ok()?)
    };
    // A loop through the other at one of its own vertices crosses it there, as the pin's
    // loop directions read it (`loop_touches_at`): the pair is a crossing at a loop vertex,
    // refused as crossing loops are (the pin's `LoopCrossing::AtLoopVertex`), not a touch.
    let at_vertex = |a: SegmentRef, b: SegmentRef| -> Option<bool> {
        let (sa, sb) = (seg(a)?, seg(b)?);
        Some(
            crosses_at_joint(sa, next(a, -1)?, next(a, 1)?, sb, tol)
                || crosses_at_joint(sb, next(b, -1)?, next(b, 1)?, sa, tol),
        )
    };
    let touch = pairs
        .into_iter()
        .find(|&(a, b)| (one || a.in_loop != b.in_loop) && at_vertex(a, b) != Some(true))
        .and_then(|(a, b)| Some(Loops::Touch(contact_of(seg(a)?, seg(b)?, tol))));
    Ok(touch.unwrap_or(neither))
}

/// Whether segment `x` (`before` and `after` its neighbours in its loop) passes through
/// segment `y` at one of its ends: that end lies within `tol` of `y`, away from `y`'s own
/// ends, and the loop arrives on one side of `y` and leaves on the other (each by more than
/// the rounding of its turn). `false` where `y` is not a line, an arc or a circle.
fn crosses_at_joint(x: &Segment, before: &Segment, after: &Segment, y: &Segment, tol: f64) -> bool {
    let ends = [
        (x.start(), before.derivative_at(1.0), x.derivative_at(0.0)),
        (x.end(), x.derivative_at(1.0), after.derivative_at(0.0)),
    ];
    ends.into_iter().any(|(p, into, out)| {
        if (p - y.start()).length() <= tol || (p - y.end()).length() <= tol {
            return false;
        }
        let Some(along) = tangent_on(y, p, tol) else {
            return false;
        };
        let turn = |d: Vec2| {
            let t = along.x * d.y - along.y * d.x;
            let floor = 64.0 * f64::EPSILON * along.length() * d.length();
            if t > floor {
                1
            } else if t < -floor {
                -1
            } else {
                0
            }
        };
        // arriving from the side of `-into`, leaving to the side of `out`
        let (from, to) = (-turn(into), turn(out));
        from != 0 && to != 0 && from != to
    })
}

/// The direction `y` runs at `p`, where `p` lies within `tol` of it: a line's, or an arc's or
/// a circle's tangent the way it turns. `None` for another kind, or where `p` is off it.
fn tangent_on(y: &Segment, p: Point2, tol: f64) -> Option<Vec2> {
    match *y {
        Segment::Line { start, end } => {
            let d = end - start;
            let len = d.length();
            let v = p - start;
            let along = d.dot(v) / len;
            let off = (d.x * v.y - d.y * v.x).abs() / len;
            (len > tol && off <= tol && along > -tol && along < len + tol).then_some(d)
        }
        Segment::Arc { centre, sense, .. } | Segment::Circle { centre, sense, .. } => {
            let (_, r, a0, sweep) = arc_span(y)?;
            let v = p - centre;
            let on = (v.length() - r).abs() <= tol
                && (scx_num::fmath::atan2(v.y, v.x) - a0).rem_euclid(2.0 * core::f64::consts::PI)
                    <= sweep + tol / r;
            let ccw = Vec2::new(-v.y, v.x);
            on.then_some(match sense {
                Sense::Forward => ccw,
                Sense::Reversed => -ccw,
            })
        }
        _ => None,
    }
}

/// How two segments that touch without crossing meet: [`WallContact::RunAlong`] where they
/// lie on one line or one circle (within `tol`) and share more than `tol` of it, the pin's
/// overlap solution; [`WallContact::Touch`] otherwise.
fn contact_of(a: &Segment, b: &Segment, tol: f64) -> WallContact {
    let along = match (a, b) {
        (
            Segment::Line {
                start: a0, end: a1, ..
            },
            Segment::Line {
                start: b0, end: b1, ..
            },
        ) => {
            let d = *b1 - *b0;
            let len = d.length();
            len > tol && {
                let u = d / len;
                let off = |p: Point2| {
                    let v = p - *b0;
                    (u.x * v.y - u.y * v.x).abs()
                };
                let at = |p: Point2| u.dot(p - *b0);
                let (s0, s1) = (at(*a0), at(*a1));
                off(*a0) <= tol
                    && off(*a1) <= tol
                    && s0.max(s1).min(len) - s0.min(s1).max(0.0) > tol
            }
        }
        _ => match (arc_span(a), arc_span(b)) {
            (Some((ca, ra, a0, sa)), Some((cb, rb, b0, sb))) => {
                (ca - cb).length() <= tol
                    && (ra - rb).abs() <= tol
                    && shared_turn(a0, sa, b0, sb) * ra.max(rb) > tol
            }
            _ => false,
        },
    };
    if along {
        WallContact::RunAlong
    } else {
        WallContact::Touch
    }
}

/// An arc's or circle's centre, radius, start angle and counter-clockwise sweep; `None` for
/// another kind.
fn arc_span(s: &Segment) -> Option<(Point2, f64, f64, f64)> {
    let tau = 2.0 * core::f64::consts::PI;
    match *s {
        Segment::Circle {
            centre,
            radius,
            seam,
            ..
        } => {
            let from = if seam == UnitVec2::X {
                0.0
            } else {
                scx_num::fmath::atan2(seam.y, seam.x)
            };
            Some((centre, radius, from, tau))
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let angle = |p: Point2| {
                let v = p - centre;
                scx_num::fmath::atan2(v.y, v.x)
            };
            let (from, to) = match sense {
                Sense::Forward => (start, end),
                Sense::Reversed => (end, start),
            };
            let a0 = angle(from);
            let sweep = (angle(to) - a0).rem_euclid(tau);
            Some((centre, (start - centre).length(), a0, sweep))
        }
        _ => None,
    }
}

/// The angle two counter-clockwise spans of one circle share (`a0` and `b0` their starts,
/// `sa` and `sb` their sweeps, each at most a turn): the larger of the two overlaps, one
/// span taken from where the other starts each way round.
fn shared_turn(a0: f64, sa: f64, b0: f64, sb: f64) -> f64 {
    let tau = 2.0 * core::f64::consts::PI;
    // `b`'s start from `a`'s, and `a`'s from `b`'s, counter-clockwise in [0, tau).
    let ab = (b0 - a0).rem_euclid(tau);
    let ba = (a0 - b0).rem_euclid(tau);
    (sa - ab).min(sb).max(0.0).max((sb - ba).min(sa).max(0.0))
}

/// The loops of a plane face as segments in the coordinates `((p - o).x, (p - o).y)` of
/// orthonormal `x, y` in its plane (lines, arcs and circles), in the face's loop order, an
/// arc read through its ends to their records ([`Segment::held_on_circle`]); `None` for
/// another edge.
pub(crate) fn plane_loops(
    face: Face<'_>,
    o: Point3,
    x: Vec3,
    y: Vec3,
) -> Option<Vec<Vec<Segment>>> {
    plane_loops_reading(face, o, x, y, None, false)
}

/// Pays for a reading of the outline of `face` ([`plane_loops_reading`]): loop by loop its edges, and
/// the control points of a NURBS one before they are read.
pub(crate) fn pay_outline(
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetError> {
    for lp in face.loops() {
        for u in lp.uses() {
            let poles = match u.edge().shape() {
                EdgeShape::Curve {
                    curve: Curve::Nurbs(c),
                    ..
                } => c.points().len(),
                _ => 0,
            };
            stop.check().map_err(|_| OffsetError::Stopped)?;
            let units = 1 + u64::try_from(poles).unwrap_or(u64::MAX - 1);
            budget.charge(units).map_err(|_| OffsetError::Exhausted)?;
        }
    }
    Ok(())
}

/// [`plane_loops`], a NURBS edge of any degree also read as the circular arc it is
/// proved within `arc_tol` of ([`Curve::runs_along_arc`], the pin's `create_analytic_curve`
/// read-back; a section curve fitted on a net is a cubic), its proved distance held as the arc's own ([`Segment::held_on_circle`]).
/// Arcs of an ellipse are read with `ellipses`, for a caller that makes walls of them; a whole one is not.
pub(crate) fn plane_loops_reading(
    face: Face<'_>,
    o: Point3,
    x: Vec3,
    y: Vec3,
    arc_tol: Option<f64>,
    ellipses: bool,
) -> Option<Vec<Vec<Segment>>> {
    let z = x.cross(y);
    let at = |p: Point3| Point2::new((p - o).dot(x), (p - o).dot(y));
    let mut loops: Vec<Vec<Segment>> = Vec::new();
    for lp in face.loops() {
        let mut segs = Vec::new();
        for u in lp.uses() {
            let (s, e) = (u.start().point(), u.end().point());
            let seg = match u.edge().shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } => Segment::line(at(s), at(e)),
                EdgeShape::Curve {
                    curve: curve @ Curve::Nurbs(_),
                    interval,
                } => {
                    let (c, _, dist) = curve.runs_along_arc(*interval, arc_tol?)?;
                    // the arc's circle runs the curve's way (`as_arc`): forward
                    let turn = c.frame().z().as_vec().dot(z) * u.sense().sign();
                    let sense = if turn > 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    let acc =
                        |r: Option<&scx_num::Recorded>| r.map_or(0.0_f64, |r| r.acc.length().mm());
                    let held = dist
                        .max(acc(u.edge().accuracy()))
                        .max(acc(u.start().accuracy()))
                        .max(acc(u.end().accuracy()));
                    Segment::arc(at(c.frame().origin()), at(s), at(e), sense).held_on_circle(held)
                }
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => {
                    let turn = c.frame().z().as_vec().dot(z) * c.sense().sign() * u.sense().sign();
                    let sense = if turn > 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    let centre = at(c.frame().origin());
                    if u.start().id() == u.end().id() {
                        Segment::circle(centre, c.radius().mm(), sense)
                    } else {
                        // Read through its ends to their records (ruling A, 12-12).
                        let acc = |r: Option<&scx_num::Recorded>| {
                            r.map_or(0.0_f64, |r| r.acc.length().mm())
                        };
                        let held = acc(u.edge().accuracy())
                            .max(acc(u.start().accuracy()))
                            .max(acc(u.end().accuracy()));
                        Segment::arc(centre, at(s), at(e), sense).held_on_circle(held)
                    }
                }
                EdgeShape::Curve {
                    curve: Curve::Ellipse(c),
                    ..
                } if ellipses && u.start().id() != u.end().id() => {
                    let (f, a) = (c.frame(), c.semi_x().mm());
                    let major = f.x().as_vec() * a;
                    let turn = f.z().as_vec().dot(z) * c.sense().sign() * u.sense().sign();
                    let sense = if turn > 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    let major = Vec2::new(major.dot(x), major.dot(y));
                    let ratio = c.semi_y().mm() / a;
                    Segment::ellipse(at(f.origin()), major, ratio, [at(s), at(e)], sense)
                }
                _ => return None,
            };
            segs.push(seg);
        }
        loops.push(segs);
    }
    Some(loops)
}

#[cfg(test)]
mod tests {

    use super::*;

    /// Only what says that no wall comes of the shorter run-on is told as the whole run-on's refusal.
    #[test]
    fn a_defect_with_a_shorter_run_on_stays_a_defect() {
        let whole = || Some(OffsetError::NoSolid);
        assert_eq!(named(OffsetError::NotSolid, whole()), OffsetError::NoSolid);
        assert_eq!(named(OffsetError::NotSolid, None), OffsetError::NotSolid);
        for e in [
            OffsetError::Defect(crate::error::OffsetDefect::Geometry),
            OffsetError::Stopped,
            OffsetError::Exhausted,
        ] {
            assert_eq!(named(e.clone(), whole()), e);
        }
    }

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    /// The planar read leaves the walls of a bore, and a plane they meet in an ellipse; the planes it
    /// reads are not asked again. What it leaves is paid for, and hears a stop.
    #[test]
    fn only_what_the_planar_read_leaves_is_read_in_space() {
        use scx_num::budget::Budget;
        use scx_num::frame::Frame;
        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let block = scx_make::block(&Frame::WORLD, [mm(10.0); 3], cx)
            .unwrap()
            .body;
        let mut bored = |lean: f64| {
            let axis = Vec3::new(lean, 0.0, 1.0);
            let at = Point3::new(5.0, 5.0, 5.0) - axis * 20.0;
            let at = Frame::new(at, axis, Vec3::Y).unwrap();
            let rod = scx_make::cylinder(&at, mm(1.0), mm(60.0), cx).unwrap().body;
            scx_boolean::boolean(&block, &rod, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body
        };
        for (body, planes, walls) in [
            (bored(0.0), 0, 1),
            (bored(0.2), 2, 1),
            (block.clone(), 0, 0),
        ] {
            let budget = &mut Budget::unlimited();
            let left = left_unread(&body, budget, &Stop::new()).unwrap();
            let flat = left.iter().filter(|f| f.outward_flat().is_some()).count();
            assert_eq!((flat, left.len()), (planes, planes + walls));
            let before = budget.used();
            curved_loops_hold(&body, &left, budget, &Stop::new()).unwrap();
            let used = budget.used() - before;
            assert_eq!(used > 0, !left.is_empty());
            if used > 0 {
                let short =
                    curved_loops_hold(&body, &left, &mut Budget::new(used - 1), &Stop::new());
                assert_eq!(short, Err(OffsetError::Exhausted));
                let stop = Stop::new();
                stop.set();
                let stopped = curved_loops_hold(&body, &left, &mut Budget::unlimited(), &stop);
                assert_eq!(stopped, Err(OffsetError::Stopped));
            }
        }
    }

    /// The last check goes on what the steps before it left of the limit and is told with them: every limit
    /// short of both ends as spent, a stop as a stop, and neither as a body that passed.
    #[test]
    fn the_last_check_is_told_and_held_to_the_rest() {
        use scx_brep::op::PlainCx;
        const BEFORE: u64 = 10;
        let doc = scx_brep::Document::default();
        let side = Length::from_mm(10.0);
        let at = scx_num::frame::Frame::WORLD;
        let block = scx_make::block(&at, [side; 3], &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let open = BTreeSet::new();
        let whole = Offsetting::Body {
            open: &open,
            inset: false,
        };
        for how in [Offsetting::Faces, whole] {
            let ask = |limit: u64, stop: &Stop| {
                let mut own = PlainCx::with_budget(limit);
                let cx = &mut own.cx_stopping(&doc, stop);
                let report = Report::<Offset>::empty(BEFORE);
                let mut done = Done::new(block.clone(), scx_brep::Changes::default(), report);
                let held = gate_told(&mut done, how, cx);
                let Report { work, .. } = done.report;
                (held.map(|()| work), cx.scratch.charged())
            };
            let (work, charged) = ask(u64::MAX, &Stop::new());
            let work = work.unwrap();
            assert!(charged > 0);
            assert_eq!(work, BEFORE + charged);
            for limit in 0..work {
                let (held, _) = ask(limit, &Stop::new());
                assert_eq!(held, Err(OffsetError::Exhausted), "{limit} of {work}");
            }
            assert_eq!(ask(work, &Stop::new()), (Ok(work), charged));
            let stop = Stop::new();
            stop.set();
            assert_eq!(ask(u64::MAX, &stop).0, Err(OffsetError::Stopped));
        }
    }

    /// Row PF9764: a block's side moved out, which the winding route builds. It is asked where
    /// a local operation refused; one that was stopped, ran out or failed its postcondition
    /// refused nothing, and its error comes back though the route could build.
    #[test]
    fn only_a_refusal_is_resolved_by_winding() {
        use scx_brep::StructureCause;
        use scx_curve::CurveError;
        use scx_num::budget::{Budget, Exhausted};
        use scx_num::frame::Frame;
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let side = Length::from_mm(10.0);
        let body = scx_make::block(&Frame::WORLD, [side; 3], cx).unwrap().body;
        let face = body.faces().next().unwrap().id();
        let asks = [(face, Length::from_mm(1.0))];
        let mut ask = |e: LocalError| {
            let budget = &mut Budget::unlimited();
            resolve(&body, &asks, OffsetError::Local(e), false, budget, cx)
        };
        let refused = LocalError::Refused(LocalRefusal::NoFace(face));
        assert!(ask(refused).is_ok());
        // walls moved past each other are told by the finish, as a loop or shell turned over
        let turned = FinishCause::Geometry(GeometryCause::LoopOrientation { face, lp: 0 });
        assert!(ask(LocalDefect::Finish(turned).into()).is_ok());
        let shell = body.shells().next().unwrap();
        let inward = FinishCause::Orientation(OrientationCause::Inward {
            shell: shell.id(),
            region: shell.region().id(),
            volume: 1.0,
        });
        assert!(ask(LocalDefect::Finish(inward).into()).is_ok());
        let ran_out: LocalError = CurveError::Exhausted(Exhausted { limit: 7 }).into();
        let open = PcurveWriteError::LoopOpen {
            lp: 0,
            at: 1,
            gap: 2.0,
        };
        assert!(ask(LocalDefect::Pcurves(open).into()).is_ok());
        let edge = body.edges().next().unwrap().id();
        let pending = LocalDefect::Pcurves(PcurveWriteError::Pending { edge });
        let no_curve = LocalDefect::Finish(FinishCause::MissingCurve { edge });
        // a finish that refused the draft for another cause is a fault of what drew it
        let no_outside = LocalDefect::Finish(FinishCause::Structure(StructureCause::Outside));
        for (e, kind) in [
            (LocalError::Stopped, ErrorKind::Cancelled),
            (ran_out, ErrorKind::Exhausted),
            (LocalDefect::Boundary.into(), ErrorKind::Defect),
            (no_curve.into(), ErrorKind::Defect),
            (no_outside.into(), ErrorKind::Defect),
            (pending.into(), ErrorKind::Defect),
        ] {
            let got = ask(e.clone()).unwrap_err();
            assert_eq!(got.kind(), kind, "{got:?}");
            assert_eq!(got, OffsetError::Local(e));
        }
    }

    /// A spent budget or a stop is no refusal the meridian section may settle, in whatever it is
    /// wrapped; a refusal wrapped the same way is one.
    #[test]
    fn a_spent_step_is_not_read_in_the_section() {
        use scx_blend::InsertError;
        use scx_curve::CurveError;
        use scx_num::budget::Exhausted;
        let ran_out = Exhausted { limit: 7 };
        let curve: LocalError = CurveError::Exhausted(ran_out).into();
        for e in [
            OffsetError::Round(InsertError::Exhausted(ran_out)),
            OffsetError::Round(InsertError::Stopped),
            OffsetError::Local(curve),
            OffsetError::Local(LocalError::Stopped),
        ] {
            assert!(e.spent() && !sectioned(&e), "{e:?}");
        }
        let refused = OffsetError::Round(InsertError::OtherDocument);
        assert!(!refused.spent() && sectioned(&refused));
    }

    /// A ring that was stopped or ran out is the answer, whichever stage it was at; a ring that
    /// failed leaves the wall to the general move.
    #[test]
    fn a_spent_ring_is_not_a_ring_that_failed() {
        use scx_boolean::BooleanError;
        use scx_brep::{EntityKind, TableFull};
        use scx_make::{Defect, MakeError};
        use scx_num::budget::Stop;
        let make = |e: MakeError| LocalError::from(LocalDefect::Make(e));
        let stop = Stop::new();
        stop.set();
        let stopped: MakeError = stop.check().unwrap_err().into();
        let full = MakeError::Full(TableFull {
            kind: EntityKind::Face,
        });
        assert_eq!(past_ring(make(stopped)), Some(OffsetError::Stopped));
        assert_eq!(past_ring(LocalError::Stopped), Some(OffsetError::Stopped));
        let cancelled = LocalError::Boolean(BooleanError::Cancelled);
        assert_eq!(past_ring(cancelled), Some(OffsetError::Stopped));
        let ran_out = past_ring(make(full)).unwrap();
        assert_eq!(ran_out.kind(), ErrorKind::Exhausted);
        assert_eq!(past_ring(make(MakeError::Defect(Defect::PlaneFrame))), None);
        assert_eq!(past_ring(LocalDefect::Boundary.into()), None);
    }

    /// t2 1221zzQS: each end of a kept span is held to its own recorded end and allowance.
    /// An end extended 3.5e-5 where its own allowance is 3e-5 is newly exposed, though the
    /// other end allows 4e-5 and a witness stays inside the old overall extent; a span read
    /// out of order is not one; and a span grown into a gap (`[0, 1]` to `[0, 1.5]`) is
    /// refused by its own end.
    #[test]
    fn each_end_of_a_kept_span_is_held_to_its_own_bound() {
        let was = [(0.0, 3e-5), (1.0, 4e-5)];
        assert!(ends_kept(was, [0.0, 1.0]));
        assert!(ends_kept(was, [-2.9e-5, 1.0]));
        assert!(!ends_kept(was, [-3.5e-5, 1.0]));
        assert!(ends_kept(was, [0.0, 1.0 + 3.9e-5]));
        assert!(!ends_kept(was, [0.0, 1.0 + 4.1e-5]));
        assert!(!ends_kept(was, [0.5, 0.25]));
        assert!(!ends_kept([(1.0, 3e-5), (0.0, 4e-5)], [0.25, 0.5]));
        assert!(within_ends([(0.0, 3e-5), (1.0, 4e-5)], -2.9e-5));
        assert!(!within_ends([(0.0, 3e-5), (1.0, 4e-5)], -3.5e-5));
        // A span grown past its own end into a gap.
        assert!(!ends_kept([(0.0, 0.0), (1.0, 0.0)], [0.0, 1.5]));
    }

    /// Row PF9715: a caller's stop, or its budget spent on the walk over the edge pairs of a many-sided flat net, ends the gate and is
    /// no answer about the body; the work done is noted.
    #[test]
    fn the_gate_of_a_many_sided_net_stops_and_runs_out() {
        use scx_brep::Document;
        use scx_brep::op::{NoTrace, Scratch, Settings};
        let doc = Document::default();
        let made = {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let corner = |i: u32| {
                let (y, x) = scx_num::fmath::sin_cos(core::f64::consts::TAU * f64::from(i) / 40.);
                Point2::new(9. * x, 9. * y)
            };
            let sides = (0..40).map(|i| Segment::Line {
                start: corner(i),
                end: corner((i + 1) % 40),
            });
            let region =
                scx_planar::Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
            let span = scx_make::Span::new(Length::from_mm(0.), Length::from_mm(3.));
            let world = scx_num::frame::Frame::WORLD;
            let prism = scx_make::extrude(&region, &world, span, &mut cx).unwrap();
            scx_bodyq::nurbs_twin(&prism.body, &[]).unwrap().body
        };
        let gate = |limit: u64, stop: &Stop| {
            let settings = Settings::new()
                .with_geometry_promotion_disabled(true)
                .with_budget(limit);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let done = {
                let mut budget = cx.budget();
                all_loops_hold(&made, &mut budget, &mut cx)
            };
            (done, scratch.charged())
        };
        let (done, work) = gate(u64::MAX, &Stop::new());
        assert_eq!(done, Ok(()));
        // each use of an edge, and more than a pair for each side of both ends
        assert!(work > 4 * 2 * 40 + 80, "{work}");
        assert_eq!(gate(work, &Stop::new()), (Ok(()), work));
        for limit in [0, 50, work / 2, work - 1] {
            let (done, spent) = gate(limit, &Stop::new());
            assert_eq!(done, Err(OffsetError::Exhausted), "{limit}");
            assert!(spent > limit, "{spent} of {limit}");
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(gate(u64::MAX, &stop), (Err(OffsetError::Stopped), 0));
    }

    /// t2 1221zzRA: walls that share an edge stay under the zone rule. Two pins of radius
    /// 0.07 overlapping by 1e-5 under a block, united at 1e-4 (their walls' touch recorded as
    /// two line edges): the crossing between their walls is not kept, wherever the witness,
    /// nor between a pin's wall and the block's side (no recorded contact), nor where a
    /// result moved one of them.
    #[test]
    fn walls_that_share_an_edge_keep_the_zone_rule() {
        use scx_brep::Document;
        use scx_brep::op::{NoTrace, Scratch, Settings};
        use scx_num::frame::Frame;
        use scx_num::units::Resolution;
        let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-4)).unwrap());
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let at = |o: [f64; 3]| {
            Frame::new(
                Point3::new(o[0], o[1], o[2]),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap()
        };
        let (r, o) = (0.07, 1e-5);
        let y = r - o / 2.0;
        let mm = Length::from_mm;
        let block = scx_make::block(&at([-2.0, -2.0, 0.0]), [4.0, 4.0, 1.0].map(mm), &mut cx)
            .unwrap()
            .body;
        let pin = |s: f64, cx: &mut Cx<'_>| {
            scx_make::cylinder(&at([1.5, s * y, -2.0 * r]), mm(r), mm(2.0 * r), cx)
                .unwrap()
                .body
        };
        let (one, two) = (pin(-1.0, &mut cx), pin(1.0, &mut cx));
        let union = |a: &Brep, b: &Brep, cx: &mut Cx<'_>| {
            scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Union, cx)
                .unwrap()
                .body
        };
        let b = union(&block, &one, &mut cx);
        let body = union(&b, &two, &mut cx);
        let walls: Vec<FaceId> = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(Face::id)
            .collect();
        let [a, c] = walls[..] else {
            panic!("{walls:?}");
        };
        let side = body
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().as_vec().cross(Vec3::new(1.0, 0.0, 0.0)).length() < 1e-12)
            })
            .unwrap()
            .id();
        // A point of the lens's crossing: half its chord off the pins' midline, at mid-height.
        let half = (r * r - y * y).sqrt();
        let witness = Point3::new(1.5 + half, 0.0, -r);
        assert!(!contact_kept(&body, &body, a, c, witness));
        assert!(!contact_kept(&body, &body, a, side, witness));
        assert!(!contact_kept(&body, &body, side, c, witness));
        // A witness away from the lens, past the reach: a new intersection.
        assert!(!contact_kept(
            &body,
            &body,
            a,
            c,
            Point3::new(1.5, 0.0, -r + 0.5)
        ));
        // The walls of another body (one pin moved 2e-5 deeper) do not keep this one's contact.
        let deeper = |s: f64, cx: &mut Cx<'_>| {
            scx_make::cylinder(&at([1.5, s * (y - 1e-5), -2.0 * r]), mm(r), mm(2.0 * r), cx)
                .unwrap()
                .body
        };
        let d1 = deeper(-1.0, &mut cx);
        let b2 = union(&block, &d1, &mut cx);
        let other = union(&b2, &two, &mut cx);
        assert!(!contact_kept(&body, &other, a, c, witness));
    }

    #[test]
    fn walls_that_share_a_stretch_run_along_and_others_touch() {
        let tol = 1e-6;
        let line = |a: Point2, b: Point2| Segment::line(a, b);
        // Collinear lines sharing 2 of their length; end to end, and tangent to a circle.
        let along = contact_of(
            &line(p(0.0, 0.0), p(5.0, 0.0)),
            &line(p(7.0, 0.0), p(3.0, 0.0)),
            tol,
        );
        assert_eq!(along, WallContact::RunAlong);
        let ends = contact_of(
            &line(p(0.0, 0.0), p(5.0, 0.0)),
            &line(p(5.0, 0.0), p(9.0, 0.0)),
            tol,
        );
        assert_eq!(ends, WallContact::Touch);
        let tangent = contact_of(
            &line(p(0.0, 0.0), p(5.0, 0.0)),
            &Segment::circle(p(2.0, 1.0), 1.0, Sense::Forward),
            tol,
        );
        assert_eq!(tangent, WallContact::Touch);
        // Arcs of one circle: a quarter and a half overlapping by a quarter turn, either way
        // round; and two quarters meeting end to end.
        let arc = |a: Point2, b: Point2, s| Segment::arc(p(0.0, 0.0), a, b, s);
        let shared = contact_of(
            &arc(p(1.0, 0.0), p(0.0, 1.0), Sense::Forward),
            &arc(p(-1.0, 0.0), p(1.0, 0.0), Sense::Reversed),
            tol,
        );
        assert_eq!(shared, WallContact::RunAlong);
        let met = contact_of(
            &arc(p(1.0, 0.0), p(0.0, 1.0), Sense::Forward),
            &arc(p(0.0, 1.0), p(-1.0, 0.0), Sense::Forward),
            tol,
        );
        assert_eq!(met, WallContact::Touch);
        // A circle and an arc of it.
        let whole = contact_of(
            &Segment::circle(p(0.0, 0.0), 1.0, Sense::Reversed),
            &arc(p(0.0, -1.0), p(1.0, 0.0), Sense::Forward),
            tol,
        );
        assert_eq!(whole, WallContact::RunAlong);
    }

    /// Only a refusal of the body, or a search that met its own limit, leaves the smooth carry to try. The
    /// caller's grant, a stop and a defect stay the answer.
    #[test]
    fn the_smooth_carry_follows_a_refusal_alone() {
        use scx_check::Why;
        let left = |why| OffsetError::FacesUndecided {
            a: FaceId::from_raw(1),
            b: FaceId::from_raw(2),
            why,
        };
        let changes = OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            faces: vec![],
            cause: None,
        });
        for (e, may) in [
            (changes, true),
            (left(Why::Ceiling), true),
            (left(Why::Exhausted), false),
            (OffsetError::Exhausted, false),
            (OffsetError::Stopped, false),
            (
                OffsetError::Defect(crate::error::OffsetDefect::Geometry),
                false,
            ),
        ] {
            assert_eq!(smooth_may_follow(&e), may, "{e:?}");
        }
    }

    /// The carry after the join works on what the join left: with the grant spent it ends so, and the refusal
    /// isn't said; stopped, it is stopped; with enough it builds, and owes the retry.
    #[test]
    fn the_smooth_carry_has_only_what_the_join_left() {
        use scx_brep::op::PlainCx;
        use scx_num::frame::Frame;
        use scx_num::vector3d::Vec3;
        const PLENTY: u64 = 1 << 40;
        let doc = scx_brep::Document::default();
        let mut own = PlainCx::new();
        let cx = &mut own.cx(&doc);
        let mm = Length::from_mm;
        let ring = scx_make::torus(&Frame::WORLD, mm(10.), mm(3.), cx);
        let ring = ring.unwrap().body;
        let at = Frame::new(Point3::new(2., 0., 0.), Vec3::X, Vec3::Y).unwrap();
        let faces: Vec<_> = ring.faces().map(Face::id).collect();
        let tool = scx_boolean::Tool::Surface(&Surface::Plane(scx_surface::Plane::new(at)));
        let b = scx_boolean::split_faces(&ring, &faces, &[tool], cx).unwrap();
        let b = b.body;
        let asks: Vec<_> = b.faces().map(|f| (f.id(), mm(0.5))).collect();
        let after = |grant: u64, spent: u64, stop: bool| {
            let mut own = PlainCx::with_budget(grant);
            let cx = &mut own.cx(&doc);
            if stop {
                cx.stop.set();
            }
            cx.scratch.note_charged(spent);
            let mark = cx.scratch.owed_mark();
            let made = smoothed(
                &b,
                &asks,
                Offsetting::Faces,
                OffsetError::NoSolid,
                (0, 0),
                cx,
            );
            made.map(|mut g| {
                g.done.settle(cx.scratch, mark);
                let owes = |w: &scx_brep::op::Warning| format!("{w:?}").contains("ScxRetry");
                g.done.report.warnings.iter().any(owes)
            })
        };
        assert!(after(PLENTY, 0, false).unwrap());
        for spent in [PLENTY - 10, PLENTY, PLENTY + 1] {
            let e = after(PLENTY, spent, false).unwrap_err();
            assert_eq!(e, OffsetError::Exhausted, "{spent}");
        }
        assert_eq!(after(PLENTY, 0, true).unwrap_err(), OffsetError::Stopped);
    }

    #[test]
    fn a_pair_left_undecided_is_named_not_exhausted() {
        use scx_check::Why;
        let (a, b) = (FaceId::from_raw(3), FaceId::from_raw(7));
        let undecided = |why| Undecided::FacesCross {
            a,
            b,
            depth: scx_surface::Bracket::new(0.0, f64::INFINITY).unwrap(),
            allowed: Length::from_mm(1e-3),
            why,
        };
        // Nothing found, nothing undecided: the gate passes.
        assert_eq!(faces_verdict(&[], &[]), Ok(()));
        // An undecided pair is refused with the pair and its cause, whichever the cause.
        for why in [
            Why::Exhausted,
            Why::Tangent,
            Why::AtAllowance,
            Why::Enclosure,
        ] {
            assert_eq!(
                faces_verdict(&[], &[undecided(why)]),
                Err(OffsetError::FacesUndecided { a, b, why })
            );
        }
        // Other undecided questions are not this gate's.
        assert_eq!(
            faces_verdict(
                &[],
                &[Undecided::ShellsTouch {
                    a,
                    b,
                    allowed: Length::from_mm(1e-3),
                    why: Why::Tangent
                }]
            ),
            Ok(())
        );
    }

    /// Row PF6377: a direct edit's result with a pair its gate cannot settle stands, and says so,
    /// its edges' records as they were.
    #[test]
    #[allow(clippy::unwrap_used)]
    fn a_direct_edit_owes_the_pair_its_gate_cannot_settle() {
        use scx_brep::Document;
        use scx_brep::op::{PlainCx, WarningKind};
        use scx_num::frame::Frame;
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let block = scx_make::block(&Frame::WORLD, [1.0; 3].map(Length::from_mm), cx).unwrap();
        let none = scx_brep::Changes::default();
        let mut made: Done<Offset> = Done::new(block.body, none, Report::empty(0));
        let ids: Vec<FaceId> = made.body.faces().map(Face::id).collect();
        let open = Undecided::FacesCross {
            a: ids[0],
            b: ids[1],
            depth: scx_surface::Bracket::new(0.0, f64::INFINITY).unwrap(),
            allowed: Length::from_mm(1e-3),
            why: scx_check::Why::Tangent,
        };
        let edges: Vec<String> = made
            .body
            .edges()
            .map(|e| format!("{:?}", e.accuracy()))
            .collect();
        let mark = cx.scratch.owed_mark();
        owe_open(&[], &mut made.body, cx);
        assert!(made.body.noted().is_empty());
        owe_open(&[open], &mut made.body, cx);
        made.settle(cx.scratch, mark);
        assert!(made.report.warnings.iter().any(|w| matches!(
            w.kind,
            WarningKind::Sampled {
                owed: Owed::EditPairs
            }
        )));
        let after: Vec<String> = made
            .body
            .edges()
            .map(|e| format!("{:?}", e.accuracy()))
            .collect();
        assert_eq!(edges, after);
    }

    /// Row PF5346: the feature split stands in for the join only for the pin's solid inset
    /// with rounded edges, every face of the body asked once at one inward distance. An
    /// extended join, a face left out, a face asked at another distance or twice, and an
    /// outward move are not it.
    #[test]
    #[allow(clippy::unwrap_used)]
    fn only_a_whole_rounded_inset_at_one_wall_takes_the_split() {
        use scx_brep::Document;
        use scx_brep::op::PlainCx;
        use scx_num::frame::Frame;
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let body = scx_make::block(&Frame::WORLD, [40.0, 30.0, 20.0].map(mm), cx)
            .unwrap()
            .body;
        let whole_inset =
            |asks: &[(FaceId, Length)], join| whole_inset(&body, asks, join).map(Length::mm);
        let all: Vec<(FaceId, Length)> = body.faces().map(|f| (f.id(), mm(-2.0))).collect();
        assert_eq!(whole_inset(&all, Join::Round), Some(-2.0));
        assert_eq!(whole_inset(&all, Join::Extend), None, "extended");
        assert_eq!(whole_inset(&all[1..], Join::Round), None, "a face left out");
        let mut unequal = all.clone();
        unequal[0].1 = mm(-3.0);
        assert_eq!(whole_inset(&unequal, Join::Round), None, "unequal walls");
        let mut twice = all.clone();
        twice.push(all[0]);
        assert_eq!(whole_inset(&twice, Join::Round), None, "a face asked twice");
        let out: Vec<(FaceId, Length)> = all.iter().map(|&(f, _)| (f, mm(2.0))).collect();
        assert_eq!(whole_inset(&out, Join::Round), None, "outward");
        assert_eq!(whole_inset(&[], Join::Round), None, "no asks");
    }
}
