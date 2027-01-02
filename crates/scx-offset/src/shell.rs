// Written for solidcorex. Apache-2.0.
//! The shell (research 80 §6e, row `OF5`): [`shell`] hollows a solid into a wall of one
//! thickness, leaving some faces open, and [`offset_sheet`] moves every face of a body.
//!
//! **How.** The wall's other side is the body with every closed face offset by the
//! thickness and every open face left where it is: [`offset_faces`](crate::offset_faces) with [`Join`], so the
//! wall's other side is exact wherever the offset is, and refused wherever it is (a change
//! of topology is `TopologyChanges`). Where each open face is one plain face (one loop, no
//! seam or pole) on the same surface in both bodies, no two open faces meet,
//! and the offset kept the body's faces, the shell is written directly into the body's
//! draft:
//!
//! - **Inward** (a negative thickness): the body is the outside; the offset (the cavity) is
//!   copied in, each face's sides turned to face the material, its records lineage
//!   [`Origin::Offset`] of the face, edge or vertex it offsets.
//! - **Outward** (positive): the offset is copied in as the outside, and the body's own
//!   faces turn round to line the cavity.
//! - **Closed** (no open face): the lining is its own shell around a new void region.
//! - **Open faces**: the cavity reaches the outside through each open face, so each open
//!   face becomes its rim: it keeps its id, and gains the cavity's loop on its plane as a
//!   hole (inward), or takes the offset's loop as its outer loop and turns its own into the
//!   hole (outward).
//!
//! A rim is also written directly where the open face is a cap (one seam, one pole, one
//! circle) and its offset is a cap on the same surface and pole inside it: the rim is the
//! band between the two circles (research 74 §94, `CO14b`), as for a dome opened at its top.
//!
//! Otherwise (open faces that meet, a body of planes the offset built afresh, a direct write
//! the gate refuses as `TopologyChanges`) the shell is the Boolean of the
//! body and its offset (research 74 §93, `CO14`): the body less the cavity inward, the grown
//! body less the body outward, each open face the offset kept stated as lying on its offset.
//! Walls that just meet leave a flat cavity, a set of no volume: the shell is the body.
//!
//! **Topology changes** (research 74 §94, `CO13`). Where the offset itself refuses with
//! `TopologyChanges` or `ConePastApex`, an inward shell of a revolved or prism body that is
//! the intersection of its faces' sides is built from its plane section (`regions`): the body
//! less the closed faces' offset sides, by the Boolean. A face's surface collapsing (a round
//! the wall turns inside out) goes the same way, its convex rounds read by their support
//! lines (research 74 §95, `CO12b`); a cavity that vanishes there keeps the refusal.
//! A closed shell whose pockets' grown walls break through the body's own offset (a hole
//! beside a rim) is the body less its pockets' filled body moved in, less each pocket grown
//! out (`crate::features`, row PF1277), with either join. An outward shell whose boss grows past the face
//! it stands on (a pipe on a disc's side, over the rounds of the disc's rims) is the grown body of what
//! the boss stands on and the grown boss, united (`crate::bosses`, issue 2622), with [`Join::Extend`].
//! Anything else keeps the refusal.
//!
//! **Rounded wall** ([`Join::Round`], research 74 §95, `CO17`). The rounded offset adds faces
//! (tubes and balls where the offsets part), so the shell is always the Boolean of the body
//! and the offset. Where the offset refuses for a change of topology or a collapse, a prism
//! open only at its caps is shelled by its section's erosion (`regions`).
//!
//! **An open face smooth to a wall that stays** (#25032). The wall's offset, extended, ends
//! on the open face's surface where it reaches it: a capsule open at its dome keeps the dome
//! up to its inner wall. Open faces that meet on one stored sphere open as one face
//! ([`one_opening`]), so a split of the dome does not move the rim; what is left of it is split
//! as it was. Where the offset cannot
//! reach a flat open face, the wall ends in a flat face under the edge: the cavity steps
//! square up to the opening from the wall's offset, the lens the step cuts in the open face's
//! neighbour resolved by `scx_local`'s crossing (PF1283 to PF1285).
//!
//! Outward the wall ends square at the line where it meets the open face, also where its offset, run on, would come back
//! to a hollow one (#3424, D195). There, and where the offset can't leave the open face, a grown body is made by
//! growing every face and taking off what stands on the open ones (`crate::smooth_opening`).
//!
//! The result passes the executive's gate (no loops crossing on a plane face, no two faces
//! passing through each other), so a cavity reaching through the outside is
//! `TopologyChanges`, never a self-crossing body. Two of the input's faces the wall keeps
//! as they were are not asked again (row `PF1445`): they crossed nowhere before the shell.
//!
//! **Wall room.** A wall that does not fit is [`OffsetError::WallTooThin`] with the wall the
//! body has room for: a face's surface collapsing (a cylinder's radius) names that face and its
//! radius less two zones, a wall that builds (a cavity within half the zone of its axis is gone
//! and one within the zone is not built, so the radius itself and anything within a zone of it
//! do not build; row PF3061, `room`); a fold's is the wall at or past which it folds, an upper
//! bound on any wall that builds (the pin's sampled search, `Owed::FoldWall`); a convex body of
//! planes whose offsets miss each other gives the reach's overshoot. A wall under a fold's room
//! can still be refused where the face's continuation the meets need is undefined at it:
//! [`OffsetError::ContinuationUndefined`], naming the face and the wall. A rod whose wall
//! leaves its cavity a diameter under the zone has no cavity at the resolution: it is gone, the
//! body returned with a warning on each open face, or on the rod's wall where none is open (row
//! PF3289, `cavity_gone`); so is a cavity whose walls just meet (flat, its largest ball's
//! diameter under the zone, row PF3362), the solid region named where no face is open. A rod's
//! cavity whose diameter is from the zone to two zones, and whose length along the axis between
//! the moved ends is at least the zone, stays but is not built: its wall is refused naming the
//! room. Where the moved ends leave no such length (a disc whose end walls meet) no cavity
//! stays: with ends square to the axis a flat cavity under the zone is gone as where walls meet,
//! and a wall past the ends' meeting names the room of that meeting, not of the radius (rows
//! PF3415, PF3418); slanted, the shell takes its general route. A rod's wall may be a cylinder
//! in several faces (PF3416); a ball's cavity, and a rod's whose rounded ends the wall drops,
//! are read the same way (PF3417).
//!
//! **Not built** (listed in research 80 `OF5 as built`): thin features (a pin thinner than
//! the wall taken off, shelled round and put back), a body already hollow, and everything
//! `offset_faces` refuses.

use std::borrow::Borrow;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_bodyq::BodyqError;
use scx_boolean::{
    BooleanError, BooleanOp, BooleanRefusal, Fact, Incidences, NoItems, ReadRepaired, Repair,
    analytic_reading, boolean, boolean_given, uncontacted, with_analytics_repaired,
};
use scx_brep::op::{Cx, Done, Event, Mm, NotHonoured, Proofs, Report, Warning, WarningKind};
use scx_brep::{
    Brep, CellSides, Changes, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, EntityChanges,
    FaceId, FaceRecord, FaceSide, Fin, FitCause, FittedUse, LoopRecord, LoopsRegion, Origin,
    PcurveWriteError, RegionId, ShellId, ShellRecord, UseGeom, UvSide, VertexId,
};
use scx_curve::{Curve, Curve2};
use scx_local::{
    LocalCause, LocalDefect, LocalError, LocalRefusal, ReplaceRefusal, ReplaceUnsupported,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::tol::rounding_of_copies;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Definition, OffsetError as SurfaceOffsetError, ProceduralError, Surface};

use crate::between::read as pay;
use crate::consumed::shell_without_consumed;
use crate::drop::{dropped, hollow_dropped};
use crate::error::{
    OffsetDefect, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported, Part,
    ShellWhy, WallLimit,
};
use crate::join::{Join, Offset, Passed, gate_new, note_said, offset_body_by};
use crate::landing::{Choose, landed};
use crate::pinch::Pinched;
use crate::regions::{Route, by_regions};
use crate::terms::{by_more_terms, by_terms};
use crate::thin::shell_without_pins;

mod band;

/// The result kind of [`shell`]: nothing is skipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Shelled {}

impl scx_brep::op::NoSkips for Shelled {
    fn never<T>(self) -> T {
        match self {}
    }
}

/// The two shells every face of a solid lies between.
#[derive(Debug, Clone, Copy)]
struct Pair {
    /// The shell on the void side.
    void: ShellId,
    /// The shell on the solid side.
    solid: ShellId,
    /// The solid region.
    region: RegionId,
}

/// The shells every face of `body` lies between: one solid side and one void side, the same
/// pair for every face.
fn pair(body: &Brep) -> Result<Pair, OffsetError> {
    let solid = |s: ShellId| body.shell(s).is_some_and(|s| s.region().is_solid());
    let mut found: Option<Pair> = None;
    for face in body.faces() {
        let [front, back] = face.record().sides;
        let p = match (solid(front), solid(back)) {
            (false, true) => (back, front),
            (true, false) => (front, back),
            _ => return Err(OffsetError::NotSolid),
        };
        let region = body
            .shell(p.0)
            .map(|s| s.region().id())
            .ok_or(OffsetError::NotSolid)?;
        match found {
            None => {
                found = Some(Pair {
                    void: p.1,
                    solid: p.0,
                    region,
                });
            }
            Some(f) if f.solid == p.0 && f.void == p.1 => {}
            Some(_) => {
                return Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                    ShellWhy::Shells,
                )));
            }
        }
    }
    found.ok_or(OffsetError::NotSolid)
}

/// `body` hollowed into a wall of `thickness`, with the faces `open` left open (module
/// docs). A negative thickness puts the wall inside the body (the usual hollow), a positive
/// one outside it; `join` joins the wall's faces as [`offset_faces`](crate::offset_faces) does.
///
/// The work in the report is the offset's. A cavity thinner than the resolution at every
/// point is gone (the owner's 12-12 ruling), and the body is returned as it was: where the
/// walls just meet (the cavity flat, thinner than the zone), each open face is named by a
/// [`WarningKind::PickNotHonoured`] warning, [`NotHonoured::ShellWallsMeet`] (07 §12 rule 4,
/// row `PF3129`); where the whole cavity lies within the resolution of a face's axis (a rod's
/// wall left a cavity whose diameter is under the zone), each open face is named the same way,
/// [`NotHonoured::ShellCavityGone`] with the face (row `PF3289`, [`cavity_gone`]). With no
/// face open, one [`WarningKind::CavityGone`] names the solid region where the walls meet,
/// or the rod's wall (row `PF3289`; the pin refuses the first, `NoRoom`, PF1439). A body of
/// planes that is no convex solid has its whole extended cavity measured before it is gone
/// (row PF6299, `crate::terms::plane_pieces`): gone only where an upper bound on its largest
/// ball, the elbows between its pieces included, is under half the zone (zzRN).
///
/// An open face that the walls beside it cover completely can't be opened. The shell is then the one without that
/// pick, with the full wall behind the face too, and names the face by a [`NotHonoured::ShellSealed`]
/// warning (row `PF11994`, [`as_unpicked`]). Where all picks are covered it is a closed hollow, each pick named. Where the shell
/// without the pick can't be built, the one with the thin wall is given if another pick opens and a wall is proved behind the
/// face, and a [`WarningKind::ThinBehindPick`] says how thick it is at least ([`kept_thin`]). A face that
/// opens at all, however little, is open. A result walled where it was asked open is refused
/// ([`ShellWhy::OpeningLost`]; row `PF7356`, [`declared_openings`]).
///
/// The shell may be heavier than its wall asks for beside a pocket that is undercut at its mouth, where a wall of the
/// pocket leans in over it. The thickness behind that wall reaches past the plane of the mouth, so the pocket is grown
/// past that plane too, to sharp edges, and at the pocket's corners those reach farther than the wall is thick. What
/// this takes of the cavity past the plane, in a boss beside the mouth, comes in connected pieces. A piece that the
/// pocket grown to round edges does not meet stays cavity. One that it meets anywhere is taken whole, with what of it
/// lies farther from the pocket than the wall. No warning says so (row `PF11498`, `crate::features`).
///
/// # Errors
///
/// - [`OffsetError::Thickness`] for a thickness not finite or within the resolution of zero;
///   [`OffsetError::OtherDocument`]; [`OffsetError::NotSolid`] for a body that is not one
///   solid; [`OffsetError::AllOpen`]; [`OffsetError::Faces`] for an open face not in the
///   body or given twice;
/// - [`OffsetError::ContinuationUndefined`] for a wall under a fold's room whose continuation
///   past a face is not defined at it; [`OffsetError::WallTooThin`] when the wall does not
///   fit, with the room it has (also a rod's wall leaving a cavity whose diameter is from the
///   zone to two zones, not built; a body of planes that is no convex solid, an L prism, whose
///   extended walls cross by the zone or more, measured whole: row PF6299; with a face open
///   and a piece meeting later than another, no room is offered until it builds, row PF6302);
///   [`OffsetError::NoRoom`] for an inward wall refused otherwise (but for the wall's room
///   above, a fold's undefined continuation, a defect or an argument refusal) where the room
///   test shows no cavity for it, as the pin refuses `WallLeavesNoRoom` ([`no_room`], row
///   `PF4924`: a prism with an arc in its section past its room, PF1699);
///   [`OffsetError::NoSolid`] when the cavity vanishes where the room is not measured and
///   the room test shows room or does not prove its witness;
///   [`OffsetError::BossInsetsPart`] with no face open, where the shell is
///   refused otherwise and the wall parts the insets of two crossing bosses;
///   [`OffsetError::WallsMeetAcross`], where the shell is refused otherwise and two planar
///   faces face each other across material twice the wall apart;
/// - [`OffsetError::Unsupported`]: [`ShellWhy`], and every refusal of [`offset_faces`](crate::offset_faces)
///   (`TopologyChanges` among them, also for a cavity that reaches the outside);
/// - [`OffsetError::Exhausted`], [`OffsetError::Stopped`], [`OffsetError::Local`],
///   [`OffsetError::Defect`].
///
/// Where two parts of a body meet in an inner edge and the wall is so thick that their moved walls no
/// longer meet there (two rings stacked about one axis, a ball on a plate, two posts side by side),
/// the hollow goes on from part to part and is rounded about the edge, so the wall is as thick as
/// asked for (issue #4671). As long as the moved walls meet, their corner is sharp. This is built where the
/// edge is a circle about an axis both faces share, or a line along posts, and between two crossing round
/// bars (issue #4755) up to the wall at which the round folds or comes to another face
/// ([`ShellWhy::RoundMeets`]). Any other such edge (a ball on a post's side) is refused.
///
/// A solid with closed cavities shelled inward (no open face on a cavity's wall) is shelled
/// shell by shell: the outer shell's solid shelled alone, a skin of the wall round each
/// cavity as far as that solid reaches, and every cavity empty (the pin's `shell_by_shell`,
/// row `PF4579`, `crate::by_shell`).
///
/// A body in several pieces is shelled piece by piece, each with its own picks, and the walls are put
/// together (row `PF11848`, `crate::pieces`). Outward, walls that meet are one, and none stands in
/// another piece; a pick that the wall of another piece covers is left out and named
/// ([`NotHonoured::ShellSealed`]). Inward, a piece proved to have no room stays solid beside one that has: its picks
/// are named by [`NotHonoured::ShellWallsMeet`], or with none the piece by [`WarningKind::CavityGone`].
///
/// Before the faces are offset, the seam of each face that wraps about its axis is turned
/// clear of its loops, and turned back after on the faces the shell keeps ([`crate::seams`],
/// research 80 `SE1b`). Where that is refused and a seam's end may be the cause (the rim's
/// next vertex passes it, or the faces of its wrapping face no longer close or have no
/// section: a notch beside the seam, or under it), the shell is tried once more with the
/// seams turned clear of the features of their rims too; the first refusal stands if that one
/// is refused as well. A face kept whose seam ended on a feature keeps its turned seam. That
/// second try is the pin's own retry (`shell_brep_simple_reporting`, `Clearance::Features`
/// after `Clearance::Holes`), taken here only where a seam may cause the refusal; a shell it
/// builds owes [`Owed::PinRetry`], recorded on the result (RD51, PF1259). Where those are
/// refused, a last try shells the input with each sphere whose rims run round another axis
/// placed about it (a ball standing on a block's side, its poles on or beside the rim: the
/// pin's `Clearance::SpherePoles`, solidcraft#31454); it owes [`Owed::PinRetry`] too (RD102,
/// PF4928), and keeps the placed sphere; where that one runs out of budget, it is told and not the first
/// refusal. A shell built by a route taken after the faces' offset refused owes [`Owed::ScxRetry`] (RD54, PF1221).
///
/// Where two rounds turn a corner of the face they both roll on (the ends of a slot whose edges are
/// rounded) and an inward wall is thinner than they are, the patch between them is made again as they are:
/// a turn at the radius less the wall about the moved sharp edge, not the parallel of the old patch, which
/// has a hole of the wall's size about the old edge. Up to 0.4.0 some of these walls had that parallel.
/// Only the exact turn between planes is made again; a patch of another shape is offset where it stands,
/// or refused.
pub fn shell(
    body: &Brep,
    open: &[FaceId],
    thickness: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let (ran_out, charged) = (cx.scratch.overruns(), cx.scratch.charged());
    // what it tells of its work is within the grant
    let made = shelled(body, open, thickness, join, cx)
        .and_then(|done| on_balance(done, cx, |_, _, _| Ok(())));
    if cx.scratch.overruns() > ran_out
        && !matches!(&made, Err(e) if e.kind() == ErrorKind::Cancelled)
    {
        // some step had not the work it asked for: neither a body nor a refusal stands on that
        return Err(match made {
            // the step's own word for it, which names the step
            Err(e) if e.kind() == ErrorKind::Exhausted => e,
            Err(_) => OffsetError::Exhausted,
            Ok((Done { report, .. }, ())) => {
                cx.scratch.note_unreported(report.work);
                OffsetError::Exhausted
            }
        });
    }
    let (done, ()) = made?;
    // a caller that keeps its own balance reads it from the scratch
    let noted = cx.scratch.charged().saturating_sub(charged);
    let Report { work, .. } = done.report;
    cx.scratch.note_charged(work.saturating_sub(noted));
    Ok(done)
}

/// Runs `f`, a look at the shell `done`, on what the budget leaves over the work `done` tells, and tells what the look took on
/// top. All looks at a shell that is made are on this one balance. One that ends within it found what there is to find,
/// or that it can't be told; a spent balance is neither, and ends the shell, also where a bound was reached by then.
///
/// # Errors
///
/// `f`'s; [`OffsetError::Exhausted`], [`OffsetError::Stopped`]. The work is noted in the scratch then.
fn on_balance<T>(
    mut done: Done<Shelled>,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Done<Shelled>, &mut Budget, &Cx<'_>) -> Result<T, OffsetError>,
) -> Result<(Done<Shelled>, T), OffsetError> {
    let Report { work: before, .. } = done.report;
    let mut budget = cx.budget();
    budget.record(before);
    let found = pay(&mut budget, 0, cx.stop)
        .and_then(|()| f(&mut done, &mut budget, cx))
        .and_then(|found| pay(&mut budget, 0, cx.stop).map(|()| found));
    match found {
        Ok(found) => {
            done.report.extend(Report::empty(budget.used() - before));
            Ok((done, found))
        }
        Err(e) => {
            cx.scratch.note_unreported(budget.used());
            Err(e)
        }
    }
}

/// [`shell`], whose steps and looks each end with the budget.
fn shelled(
    body: &Brep,
    open: &[FaceId],
    thickness: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let t = thickness.mm();
    if !t.is_finite() || t.abs() <= body.resolution().zone().mm() {
        return Err(OffsetError::Thickness { value: t });
    }
    if body.resolution() != cx.doc.resolution() {
        return Err(OffsetError::OtherDocument);
    }
    // Before any join: a joined body has not all the faces asked for.
    asked_open(body, open)?;
    // Each piece of a body in several is hollowed by itself (row `PF11848`). Decided from its regions.
    if let Some(done) = piece_by_piece(body, open, (thickness, join), cx)? {
        return Ok(done);
    }
    let (given, tried, lost) = (body, Tried::new(cx), cx.scratch.unreported());
    // The solid's NURBS faces that are a plane, cone, cylinder or sphere are read as that surface,
    // every id kept, as the thicken's are (row `PF7975`): what is decided from the faces' closed
    // forms (a wall that closes, a round that is gone) is then decided for them too, on the body
    // that is shelled, and a hole's wall runs on as its cylinder where a net of it would pass over
    // its own start (row `PF8119`). That reading is geometry promotion (PF6194): with it disabled
    // the solid is shelled as given.
    //
    // An open round's pieces on nets of one surface go on one net first: read as a cylinder each,
    // they would be two, apart by their own roundings (row `PF7670`). A ball's pieces are read each by
    // itself, as a net run on over them all has not a ball's structure, and go on one ball after. Every id
    // is kept, so that what is said of the faces asked open is told on this body.
    //
    // A pole of a ball's net is one point to rounding alone, mostly: the ball is taken for its sphere with
    // such a pole made that point, and the result says so (row `PF8809`).
    // perf: the reading's proofs, for a solid with a net of such a surface's structure only, and once
    // more where net pieces are put on one net.
    let (mut read, repairs) = analytic(body, cx)?.unzip();
    let mut repairs = repairs.unwrap_or_default();
    let balls = open_balls(read.as_ref().unwrap_or(body), open, cx)?;
    let nets = match one_nets(body, open, |f| balls.contains_key(&f), cx) {
        Some((on, nets)) => {
            let (again, made) = analytic(&on, cx)?.unzip();
            read = Some(again.unwrap_or(on));
            repairs = made.unwrap_or_default();
            Some(nets)
        }
        None => None,
    };
    if let Some(one) = one_balls(read.as_ref().unwrap_or(body), &balls, &mut repairs, cx)? {
        read = Some(one);
    }
    let (body, nets) = (read.as_ref().unwrap_or(body), nets.as_ref());
    // A solid with closed cavities shelled inward, shell by shell: its cavities stay empty
    // (the pin's `shell_brep_full` takes `shell_by_shell` before `shell_brep`,
    // solidcraft#32524, pin #32578, row `PF4579`). Decided up front from the body's regions
    // and the open faces, not after a refusal.
    let read = tried.refused(cx);
    let mut whole = BTreeSet::new();
    let made = match crate::by_shell::shell_by_shell(body, open, thickness, join, cx) {
        Ok(Some(done)) => Ok(done),
        Err(e) => Err(e),
        Ok(None) => {
            // A feature standing on an opened face that overhangs a face tangent to it would
            // be held only along a curve: refused by name, before the offset (the pin's
            // #25732, `crate::overhang`).
            if t < 0.0
                && !open.is_empty()
                && let Some(vertex) = crate::overhang::overhang_on_opening(body, open)
            {
                return Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                    ShellWhy::OverhangsRound { vertex },
                )));
            }
            hollowed_once_or_twice(body, open, nets, (thickness, join), cx)
        }
    }
    .map(|done| read.told(done, cx))
    .and_then(|done| crate::skins::with_lost_pieces(body, open, thickness, join, done, cx))
    .and_then(|done| over_ledges(body, open, nets, (thickness, join), done, &mut whole, cx))
    .and_then(|done| {
        on_balance(done, cx, |done, budget, cx| {
            declared_openings(body, open, t, done, budget, cx)
        })
    });
    let made = match made {
        Ok((first, covered)) if !covered.is_empty() => {
            // Of its report only what it says of the covered picks holds for a shell without them.
            let mut said = first.report.clone();
            let told = said.work;
            let spent = tried.work(cx).max(told);
            let named: BTreeSet<FaceId> = covered.iter().copied().collect();
            said.warnings.retain(|w| {
                matches!(w.entity, Entity::Face(f) if named.contains(&f))
                    && matches!(w.kind, WarningKind::PickNotHonoured { .. })
            });
            said.skipped.clear();
            said.raised.clear();
            said.closed.clear();
            match as_unpicked(given, open, (thickness, join), said, spent, cx) {
                Err(e) if !matches!(e, OffsetError::Exhausted | OffsetError::Stopped) => {
                    let mut first = first;
                    // the work of the shell refused after it is told with it
                    let all = tried.work(cx).max(spent);
                    first.report = first.report.plus_work(all.saturating_sub(told));
                    cx.scratch.take_unreported(lost);
                    let (kept, proved) = on_balance(first, cx, |first, budget, cx| {
                        kept_thin(body, open, &covered, t, first, budget, cx)
                    })?;
                    if !proved {
                        let Report { work, .. } = kept.report;
                        cx.scratch.note_unreported(work);
                        return Err(e);
                    }
                    Ok(kept)
                }
                made => return made,
            }
        }
        Err(e) if let Some(face) = covered_pick(&e, open) => {
            // the refused shell's work is told with the one that is made, or noted again where none is
            let spent = tried.work(cx);
            cx.scratch.take_unreported(lost);
            let mut said = Report::empty(spent);
            said.warnings.push(Warning {
                entity: Entity::Face(face),
                kind: WarningKind::PickNotHonoured {
                    why: NotHonoured::ShellSealed,
                },
            });
            let done = as_unpicked(given, open, (thickness, join), said, spent, cx)?;
            // the other pieces of that face have to be covered too
            let (done, shut) = on_balance(done, cx, |done, budget, cx| {
                let said = &done.report.warnings;
                pay(budget, open.len() + said.len(), cx.stop)?;
                let shut = not_opened(said);
                let pieces = pieces_of(body, &open.iter().copied().collect(), face, budget, cx)?;
                pay(budget, pieces.len(), cx.stop)?;
                Ok(pieces.is_subset(&shut))
            })?;
            if !shut {
                let Report { work, .. } = done.report;
                cx.scratch.note_unreported(work);
                return Err(e);
            }
            return Ok(done);
        }
        made => made.map(|(done, _)| done),
    }
    .and_then(|done| {
        on_balance(done, cx, |done, budget, cx| {
            said_thin(body, open, t, &whole, done, budget, cx)
        })
    })
    .map(|(done, ())| done)
    .map(|mut done| {
        let said = repairs.iter().map(|&(f, r)| r.warning(f));
        done.report.warnings.extend(said);
        done.report.warnings.sort();
        done
    });
    // An inward shell refused otherwise is named by its cause where the pin finds one, in the
    // pin's order: no room shown for the wall (the pin's `shell_with`, its room test before
    // the build, `WallLeavesNoRoom`; [`no_room`], row `PF4924`), else a closed shell whose
    // crossing bosses' insets part (the pin's `shell_brep`, solidcraft#18284;
    // `crate::thin::crossing_bosses`), in place of what the unmated edge left, else two
    // planar walls whose insets meet on one plane (the pin's `meeting_planar_insets`, #18239;
    // `crate::meeting`).
    match made {
        // A wall already refused for its room keeps that name (it names the wall that fits):
        // the meeting walls are named only with the room test's cavity witness
        // (`crate::meeting`), which such a wall lacks. Faces the gate left undecided are no
        // spent budget: a wall with no room is named for it (row PF6018, a box 4 x 4.0002
        // open at its top, shelled 2.1, its turned walls passing through each other).
        Err(e)
            if t < 0.0
                && !matches!(e, OffsetError::WallTooThin { .. })
                && (matches!(e, OffsetError::FacesUndecided { .. })
                    || !matches!(e.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted)) =>
        {
            // Argument refusals and a defect keep their names, and so does a wall under a
            // fold's room whose continuation is undefined (a thinner wall may build).
            if !matches!(
                e,
                OffsetError::ContinuationUndefined { .. }
                    | OffsetError::NotSolid
                    | OffsetError::AllOpen
                    | OffsetError::Faces(_)
                    | OffsetError::Unsupported(OffsetUnsupported::Shell(ShellWhy::Shells))
            ) && e.kind() != ErrorKind::Defect
                && let Some(no_room) = no_room(body, open, -t, cx)?
            {
                return Err(no_room);
            }
            let bosses = open
                .is_empty()
                .then(|| crate::thin::crossing_bosses(body, -t))
                .flatten();
            if let Some((face, below)) = bosses {
                return Err(OffsetError::BossInsetsPart { face, below });
            }
            let mut budget = cx.budget();
            match crate::meeting::meeting_insets(body, open, -t, &mut budget, cx.stop)? {
                Some((face, largest)) => Err(OffsetError::WallsMeetAcross { face, largest }),
                None => Err(e),
            }
        }
        made => made,
    }
}

/// The shell of `body`, a solid in several pieces ([`crate::pieces`]); `None` for one of a single piece. A
/// pick that the wall of a piece beside it covers is left out and named, as [`as_unpicked`] says.
///
/// # Errors
///
/// Those of the pieces, of the shell without the covered picks, and the budget's and the stop's.
fn piece_by_piece(
    body: &Brep,
    open: &[FaceId],
    how: (Length, Join),
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let made = cx.own_budget(|budget, cx| {
        let made = crate::pieces::shelled(body, open, how, budget, cx)?;
        let Some(crate::pieces::Joined { mut done, near }) = made else {
            return Ok(None);
        };
        let mut shut = Vec::new();
        if near {
            // the pieces' shells are made of faces so read
            let plain = plainly(body, budget, cx)?;
            let body = plain.as_ref().unwrap_or(body);
            for (face, left) in unopened(body, open, &done, budget, cx)? {
                let why = match left {
                    Left::Whole => NotHonoured::ShellSealed,
                    Left::Unknown => NotHonoured::ShellNotOpened,
                };
                let said = Warning {
                    entity: Entity::Face(face),
                    kind: WarningKind::PickNotHonoured { why },
                };
                match left {
                    Left::Whole => shut.push(said),
                    Left::Unknown => done.report.warnings.push(said),
                }
            }
            done.report.warnings.sort();
        }
        done.report = Report {
            work: budget.used(),
            ..done.report
        };
        Ok::<_, OffsetError>(Some((done, shut)))
    })?;
    let Some((done, shut)) = made else {
        return Ok(None);
    };
    if shut.is_empty() {
        return Ok(Some(done));
    }
    let Report { work: spent, .. } = done.report;
    let mut said = Report::empty(spent);
    said.warnings = shut;
    as_unpicked(body, open, how, said, spent, cx).map(Some)
}

/// `done`, the shell of `body` open at `open`, with the whole wall over the ledges beside its openings that
/// the wall is too wide for (`crate::ledge`). Each of them that was made whole between planes alone goes into `whole`, with
/// the side its wall is behind.
///
/// # Errors
///
/// [`crate::ledge::walled`]'s.
fn over_ledges(
    body: &Brep,
    open: &[FaceId],
    nets: Option<&BTreeSet<FaceId>>,
    (thickness, join): (Length, Join),
    done: Done<Shelled>,
    whole: &mut BTreeSet<[FaceId; 2]>,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    if open.is_empty() {
        return Ok(done);
    }
    let opened: BTreeSet<FaceId> = open.iter().copied().collect();
    let short = |made: &Brep, ledges, on: bool, budget: &mut Budget, cx: &Cx<'_>| {
        let (read, proofs) = ((thickness.mm() > 0.0, on), cx.settings.proofs);
        crate::ledge::short(body, made, ledges, read, proofs, budget, cx.stop)
    };
    let (mut done, ledges) = on_balance(done, cx, |done, budget, cx| {
        let found = crate::ledge::narrow(body, &opened, thickness.mm(), *cx.doc, budget, cx.stop)?;
        short(&done.body, found, true, budget, cx)
    })?;
    let Some(refused) = crate::ledge::refusal(&ledges) else {
        return Ok(done);
    };
    let Report { work: before, .. } = done.report;
    let mut budget = cx.budget();
    budget.record(before);
    let shut = |done: &Done<Shelled>, budget: &mut Budget, cx: &Cx<'_>| {
        unopened(body, open, done, budget, cx)
            .map(|x| x.into_iter().map(|(f, _)| f).collect::<BTreeSet<_>>())
    };
    let opened_before = shut(&done, &mut budget, cx);
    let walled = opened_before.and_then(|before| {
        let walled = crate::ledge::walled(
            body,
            done,
            (&opened, &ledges),
            thickness.mm() > 0.0,
            &mut budget,
            cx,
            |stay, cx| match crate::by_shell::shell_by_shell(body, stay, thickness, join, cx)? {
                Some(done) => Ok(done),
                None => hollowed_once_or_twice(body, stay, nets, (thickness, join), cx),
            },
        )?;
        // the whole wall may not close an opening the shell has, nor be thin over a ledge for all that
        if !shut(&walled, &mut budget, cx)?.is_subset(&before) {
            return Err(refused);
        }
        if !short(&walled.body, ledges.clone(), false, &mut budget, cx)?.is_empty() {
            return Err(refused);
        }
        Ok(walled)
    });
    done = walled.inspect_err(|_| cx.scratch.note_unreported(budget.used()))?;
    whole.extend(ledges.iter().filter_map(crate::ledge::Ledge::told));
    // every step of it is on this one balance
    done.report = Report {
        work: budget.used(),
        ..done.report
    };
    Ok(done)
}

/// Declares every asked face that `done`, the shell of `body` by `t` open at `open`, did not open, and gives
/// those of them that it is known to have left whole: no route gives back a body as if a face it left whole had been opened (row
/// `PF7356`). A face the report names already is left to it.
///
/// What stands behind the asked face decides ([`behind`]). A wall of its own: the opening was
/// lost, a wall made that nobody asked for, and the shell is refused
/// ([`ShellWhy::OpeningLost`]). No wall of its own: the other faces' walls closed the cavity
/// before the face, and the face is named
/// ([`NotHonoured::ShellSealed`]). Where that cannot be told, or not whether all of the face is
/// still there, the face is named as not opened and no cause is claimed ([`NotHonoured::ShellNotOpened`]).
///
/// # Errors
///
/// [`ShellWhy::OpeningLost`]; [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
fn declared_openings(
    body: &Brep,
    open: &[FaceId],
    t: f64,
    done: &mut Done<Shelled>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<FaceId>, OffsetError> {
    let mut covered = Vec::new();
    pay(budget, open.len(), cx.stop)?;
    let picks: BTreeSet<FaceId> = open.iter().copied().collect();
    for (face, left) in unopened(body, open, done, budget, cx)? {
        let behind = match left {
            Left::Whole => behind(body, &picks, face, t, &done.body, budget, cx)?,
            Left::Unknown => Behind::Unknown,
        };
        let why = match behind {
            Behind::Wall => {
                return Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                    ShellWhy::OpeningLost { face },
                )));
            }
            Behind::Nothing => NotHonoured::ShellSealed,
            Behind::Unknown => NotHonoured::ShellNotOpened,
        };
        if left == Left::Whole {
            covered.push(face);
        }
        done.report.warnings.push(Warning {
            entity: Entity::Face(face),
            kind: WarningKind::PickNotHonoured { why },
        });
    }
    let (mut own, mut ends) = (Vec::new(), Vec::new());
    // the pieces of each covered face, looked at once for them all, and whether that face is the end of a wall: `None` where a
    // piece of it opens, as the others are part of that opening
    let mut known: BTreeMap<FaceId, Option<bool>> = BTreeMap::new();
    pay(budget, covered.len(), cx.stop)?;
    let whole: BTreeSet<FaceId> = covered.iter().copied().collect();
    for &f in &covered {
        pay(budget, 1, cx.stop)?;
        let end = if let Some(&end) = known.get(&f) {
            end
        } else {
            let pieces = pieces_of(body, &picks, f, budget, cx)?;
            pay(budget, pieces.len(), cx.stop)?;
            let end = if pieces.is_subset(&whole) {
                Some(ends_a_wall(
                    body, &picks, &pieces, t, &done.body, budget, cx,
                )?)
            } else {
                None
            };
            known.extend(pieces.into_iter().map(|p| (p, end)));
            end
        };
        match end {
            Some(true) => ends.push(f),
            Some(false) => own.push(f),
            None => {}
        }
    }
    said_behind(body, &ends, t, done, budget, cx)?;
    done.report.warnings.sort();
    Ok(own)
}

/// Whether the picked face in `pieces`, left whole by `made`, the shell of `body` by `t`, is the end of the wall beside it:
/// it is curved, and runs on smoothly from a closed face of another surface whose own wall is there in the cavity. That wall runs on under it and out, as under
/// a dome that is cut off flat, the dome and the flat both open (Brett, D126, row `PF7214`); the shell changes smoothly with the height of
/// the cut. A closed round smaller than the wall has no wall of its own, and what lies beside it is covered by another. No
/// wall runs on out through a flat it is smooth with, or through the rest of its own face.
///
/// # Errors
///
/// [`OffsetError::Stopped`], [`OffsetError::Exhausted`].
fn ends_a_wall(
    body: &Brep,
    open: &BTreeSet<FaceId>,
    pieces: &BTreeSet<FaceId>,
    t: f64,
    made: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    let Some(over) = body.bounding_box() else {
        return Ok(false);
    };
    let res = body.resolution();
    let picked = pieces.iter().filter_map(|&f| body.face(f));
    let curved = picked.filter(|f| !matches!(f.surface(), Surface::Plane(_)));
    for (surface, e) in curved.flat_map(|f| f.uses().map(move |u| (f.surface(), u.edge()))) {
        pay(budget, 1, cx.stop)?;
        let closed = e.fins().map(|x| x.face).find(|f| !open.contains(f));
        let Some(beside) = closed.and_then(|f| body.face(f)) else {
            continue;
        };
        let wall = wall_of(beside, t, res, budget, cx);
        pay(budget, made.faces().len(), cx.stop)?;
        let Some(wall) = wall else {
            continue;
        };
        let there =
            |f: scx_brep::Face<'_>| scx_surface::same_surface(f.surface(), &wall, &over, res);
        if scx_surface::same_surface(beside.surface(), surface, &over, res) {
            continue;
        }
        if made.faces().any(there)
            && crate::standing::tangent_within(body, e.id(), budget, cx.stop)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Says of each of the picks `covered`, left closed by `done`, the shell of `body` by `t`, how thick the wall behind it is
/// at least ([`WarningKind::ThinBehindPick`]): a proved lower bound on the distance from the face to the cavity's walls, by
/// [`scx_bodyq::faces_contact`]. A bound under the resolution is none: the two may touch. Nothing is said of a wall
/// as thick as asked. Gives whether a wall of the resolution or more is proved behind each of them.
///
/// A search that ends for its own limits leaves a good bound; one the budget ends is no answer, whatever it reached.
///
/// perf: one closest-distance search for each such pick.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
fn said_behind(
    body: &Brep,
    covered: &[FaceId],
    t: f64,
    done: &mut Done<Shelled>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    if covered.is_empty() {
        return Ok(true);
    }
    let zone = body.resolution().zone().mm();
    // Every face but those shown to be the body's outside, as what an opening left of its face, which a pick may meet at a
    // corner. One not shown so may only make the bound smaller.
    let (own, made) = (body.faces(), done.body.faces());
    let walls = cavity_walls(body, own, &done.body, made, budget, cx)?;
    let aim = scx_surface::Aim::Width(0.1 * zone);
    let mut proved = true;
    for &f in covered {
        // the walls are gone over for each pick
        pay(budget, 1 + walls.len(), cx.stop)?;
        let near = scx_bodyq::faces_contact(body, &[f], &done.body, &walls, aim, budget, cx.stop);
        pay(budget, 0, cx.stop)?;
        let least = match near {
            Ok(gap) => gap.gap.lower(),
            Err(scx_bodyq::ContactError::Short { reached, .. }) => reached.gap.lower(),
            Err(scx_bodyq::ContactError::Query(_)) => 0.0,
        };
        proved &= least >= zone;
        if least < t.abs() - zone {
            done.report.warnings.push(Warning {
                entity: Entity::Face(f),
                kind: WarningKind::ThinBehindPick {
                    at_least: (least >= zone).then(|| Mm::new(least)),
                    asked: Mm::new(t.abs()),
                },
            });
        }
    }
    Ok(proved)
}

/// The picks of `open` that are pieces of one face with `face`, itself among them: those reached from it across
/// edges on its surface. How a face is split decides nothing: where one piece opens, the others are what is
/// left of an open face, not faces of their own that the walls cover.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
fn pieces_of(
    body: &Brep,
    open: &BTreeSet<FaceId>,
    face: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let (mut pieces, mut next) = (BTreeSet::new(), vec![face]);
    let (Some(first), Some(over)) = (body.face(face), body.bounding_box()) else {
        return Ok(BTreeSet::from([face]));
    };
    let same = |f: FaceId| {
        body.face(f).is_some_and(|f| {
            scx_surface::same_surface(f.surface(), first.surface(), &over, body.resolution())
        })
    };
    while let Some(f) = next.pop() {
        pay(budget, 1, cx.stop)?;
        if pieces.insert(f) {
            pay(
                budget,
                body.face(f).map_or(0, |f| f.uses().count()),
                cx.stop,
            )?;
            next.extend(beside(body, f).filter(|n| open.contains(n) && same(*n)));
        }
    }
    Ok(pieces)
}

/// The pick of `open` that the refusal `e` of a shell shows to be covered. Every route that cuts the cavity from the
/// body states of a pick the offset kept that the cavity ends on it ([`cut_by`], the only place that states it), and
/// the Boolean finds that false where the two share no area: the walls beside the pick close the cavity before it.
fn covered_pick(e: &OffsetError, open: &[FaceId]) -> Option<FaceId> {
    let OffsetError::Boolean(BooleanError::Refused(BooleanRefusal::FalseFact {
        fact: Fact::FaceOnFace { a, .. },
    })) = e
    else {
        return None;
    };
    open.contains(a).then_some(*a)
}

/// The shell of `body` without those picks of `open` that `said` names: the walls beside such a face cover it, so it
/// can't open and gets its own wall as any closed face does (row `PF11994`). A shell made with the pick would have
/// its cavity end in the face's plane, as if it were open. `said` is said of the result too. `spent` is what finding
/// that out took: both shells are on one budget.
///
/// With fewer faces open the cavity is no larger, so a covered face stays covered, in whatever order the picks are given. A
/// further pick that is found covered only now is left out in the same way.
///
/// perf: a second shell, only where a pick is covered; one more for each pick told only by a refusal ([`covered_pick`]).
///
/// # Errors
///
/// [`shell`]'s, for the picks left.
fn as_unpicked(
    body: &Brep,
    open: &[FaceId],
    (thickness, join): (Length, Join),
    said: Report<Shelled>,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let mut budget = cx.budget();
    budget.record(spent);
    let paid = pay(&mut budget, open.len() + said.warnings.len(), cx.stop);
    // this look's own work, told with `said` on either way out; charged too, as a caller goes by the larger of the scratch's
    // counts (`Tried`). What the second shell takes is noted by itself.
    let took = budget.used().saturating_sub(spent);
    cx.scratch.note_charged(took);
    let said = said.plus_work(took);
    let made = paid.and_then(|()| {
        let covered: BTreeSet<Entity> = said.warnings.iter().map(|w| w.entity).collect();
        let left = |f: &FaceId| !covered.contains(&Entity::Face(*f));
        let picks: Vec<FaceId> = open.iter().copied().filter(left).collect();
        cx.metered(&mut budget, |cx| shell(body, &picks, thickness, join, cx))
    });
    match made {
        Ok(mut done) => {
            done.report.extend(said);
            Ok(done)
        }
        Err(e) => {
            cx.scratch.note_unreported(said.work);
            Err(e)
        }
    }
}

/// Whether `done`, a shell of `body` by `t` that ends on the planes of the picks `covered` though they stay closed, may be given
/// where the shell without them, with the whole wall behind each, can't be built (Brett, D203): only where another
/// pick opens and a wall of at least the resolution is proved behind every pick that stays closed so. Each is then
/// named with it ([`said_behind`]). `false` also where the cavity touches such a face or whether it does is
/// not told.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
fn kept_thin(
    body: &Brep,
    open: &[FaceId],
    covered: &[FaceId],
    t: f64,
    done: &mut Done<Shelled>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    pay(budget, open.len() + done.report.warnings.len(), cx.stop)?;
    let shut = not_opened(&done.report.warnings);
    let proved =
        !open.iter().all(|f| shut.contains(f)) && said_behind(body, covered, t, done, budget, cx)?;
    done.report.warnings.sort();
    Ok(proved)
}

/// Says of every lip of `done`, the shell of `body` by `t` open at `open`, beside which an inward wall
/// came out thinner than asked (`crate::strip::opening`, row `PF9220`), but for the walls `whole`, each a lip and its side,
/// that the shell has all of.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
fn said_thin(
    body: &Brep,
    open: &[FaceId],
    t: f64,
    whole: &BTreeSet<[FaceId; 2]>,
    done: &mut Done<Shelled>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), OffsetError> {
    if t < 0.0 {
        let opened = open.iter().copied().collect();
        let thin = crate::strip::opening::thin_lips(
            body, &opened, whole, -t, &done.body, budget, cx.stop,
        )?;
        pay(budget, thin.len() + done.report.warnings.len(), cx.stop)?;
        // a shell made part by part has said its own
        let mut said: BTreeSet<Warning> = done.report.warnings.iter().copied().collect();
        (done.report.warnings).extend(thin.into_iter().filter(|w| said.insert(*w)));
        done.report.warnings.sort();
    }
    Ok(())
}

/// The picks that `said` names as not honoured.
fn not_opened(said: &[Warning]) -> BTreeSet<FaceId> {
    let named = said.iter().filter_map(|w| match (w.entity, w.kind) {
        (Entity::Face(f), WarningKind::PickNotHonoured { .. }) => Some(f),
        _ => None,
    });
    named.collect()
}

/// How much of a face asked open a shell left ([`unopened`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Left {
    /// All of it.
    Whole,
    /// A point inside it at least; whether all of it is not known.
    Unknown,
}

/// The faces of `open` that the shell `done` of `body` left whole, or may have ([`left_of`]). A
/// face the report names already is left to it.
///
/// By geometry, not by the changes: outward, an id of the body's names the grown body's face, and
/// the cavity's wall is a copy.
///
/// perf: one surface comparison per open face and face of the result; where they are the same
/// surface (a rim is left), one point is placed against the result's faces (up to 18 more where
/// that one is told neither on them nor off them), and only where it is not off them all are the
/// edges read.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
fn unopened(
    body: &Brep,
    open: &[FaceId],
    done: &Done<Shelled>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<(FaceId, Left)>, OffsetError> {
    pay(budget, done.report.warnings.len(), cx.stop)?;
    let said = not_opened(&done.report.warnings);
    let mut found = Vec::new();
    for &f in open {
        pay(budget, 1, cx.stop)?;
        if said.contains(&f) {
            continue;
        }
        if let Some(asked) = body.face(f)
            && let Some(left) = left_of(body, asked, &done.body, budget, cx)?
        {
            found.push((f, left));
        }
    }
    Ok(found)
}

/// How much of `asked`, a face of `body`, the shell `made` of it left; `None` where the shell
/// opened it: a point inside it is on no face of the result, or a rim's edge runs inside it.
///
/// The faces of the result on its surface are read together, as the pieces of a split face may be
/// one there, asked open or not: the middle one of nine tiles has no edge of its own left. What
/// bounds them runs along the edges of the body's faces of that surface where nothing was opened.
/// With no other edge of theirs inside `asked`, it lies all on them or all off them, and one
/// point inside it says which: a face gone along its own edges leaves its neighbours' edges just
/// where they would be had it stayed. The point is read against the faces' trims ([`on_faces`]),
/// not within coincidence of their edges: every point of an opening narrower than two of those is
/// that near its rim. Where a wall of the cavity lies in the same plane beside the asked face, that face is told by itself: by a
/// face of the result with its edges and no other.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
fn left_of(
    body: &Brep,
    asked: scx_brep::Face<'_>,
    made: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Left>, OffsetError> {
    let Some(over) = body.bounding_box() else {
        return Ok(None);
    };
    let res = body.resolution();
    let same = |f: &scx_brep::Face<'_>| {
        scx_surface::same_surface(f.surface(), asked.surface(), &over, res)
    };
    pay(budget, made.faces().len(), cx.stop)?;
    let left: Vec<_> = made.faces().filter(same).collect();
    if left.is_empty() {
        return Ok(None);
    }
    let on = settled(asked, |uv| {
        on_faces(made, &left, asked.surface().point(uv), budget, cx)
    });
    pay(budget, 0, cx.stop)?;
    if on == Some(false) {
        return Ok(None);
    }
    // one of them bounded by the asked face's own edges alone, with a point inside that face on it, is that face: the
    // others may be walls of the cavity in its plane, beside it, whose rims need no look
    let (own, zone) = (rims(asked.uses(), budget, cx.stop)?, res.zone().mm());
    if on == Some(true) {
        for f in &left {
            let mut within = true;
            for u in f.uses() {
                pay(budget, 1 + own.len(), cx.stop)?;
                pay_same_reads(u.edge().shape(), &own, budget, cx.stop)?;
                if !runs_on(u.edge().shape(), &own, zone) {
                    within = false;
                    break;
                }
            }
            if !within {
                continue;
            }
            let itself = settled(asked, |uv| {
                let at = asked.surface().point(uv);
                on_faces(made, core::slice::from_ref(f), at, budget, cx)
            });
            pay(budget, 0, cx.stop)?;
            if itself == Some(true) {
                return Ok(Some(Left::Whole));
            }
        }
    }
    pay(budget, body.faces().len(), cx.stop)?;
    let there = body.faces().filter(same).flat_map(scx_brep::Face::uses);
    let edges = rims(there, budget, cx.stop)?;
    // An edge with these faces on all its sides (a seam, a line between two pieces) bounds
    // nothing of them.
    let bounds = |e: &scx_brep::Edge<'_>| {
        e.fins().count() < 2 || !e.fins().all(|x| left.iter().any(|f| f.id() == x.face))
    };
    let mut known = on.is_some();
    for e in left.iter().flat_map(|f| f.uses().map(scx_brep::Use::edge)) {
        pay(budget, 1 + left.len() + edges.len(), cx.stop)?;
        if !bounds(&e) {
            continue;
        }
        pay_same_reads(e.shape(), &edges, budget, cx.stop)?;
        if runs_on(e.shape(), &edges, res.zone().mm()) {
            continue;
        }
        let inside = enters(body, asked, e.shape(), budget, cx);
        pay(budget, 0, cx.stop)?;
        match inside {
            Some(true) => return Ok(None),
            Some(false) => {}
            None => known = false,
        }
    }
    Ok(Some(if known { Left::Whole } else { Left::Unknown }))
}

/// The edges of `uses`, a unit and a look at the stop for each as it is read: one plane may have thousands of holes.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
fn rims<'a>(
    uses: impl Iterator<Item = scx_brep::Use<'a>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<&'a EdgeShape>, OffsetError> {
    let mut found = Vec::new();
    for u in uses {
        pay(budget, 1, stop)?;
        found.push(u.edge().shape());
    }
    Ok(found)
}

/// What `read` says at a point inside `face`: its answer at [`Face::inner_uv`](scx_brep::Face::inner_uv),
/// and where that is none, at the first of the face's other inner points that has one (an edge
/// between two pieces may run through the first).
fn settled(face: scx_brep::Face<'_>, mut read: impl FnMut(Point2) -> Option<bool>) -> Option<bool> {
    let first = face.inner_uv()?;
    // `inner_uvs` gives the first point again, at its head.
    read(first).or_else(|| face.record().inner_uvs().into_iter().skip(1).find_map(read))
}

/// Whether `p`, a point of the surface the faces `on` of `made` share, lies on one of them:
/// `Some(true)` inside the trim of one, `Some(false)` outside the trims of all, `None` where
/// neither is proved. On an edge, or as near one as that edge's own stated accuracy, it is on
/// neither side.
fn on_faces(
    made: &Brep,
    on: &[scx_brep::Face<'_>],
    p: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Option<bool> {
    let mut side = |f: &scx_brep::Face<'_>| {
        let foot = scx_bodyq::face_uv(made, f.id(), p, budget, cx.stop).ok()?;
        let stated = f.accuracy().map_or(0.0, |a| a.length().mm());
        if foot.gap.mm() > made.resolution().zone().mm() + stated {
            return None;
        }
        let inside = match foot.side? {
            UvSide::Inside => true,
            UvSide::Outside => false,
            UvSide::Near => return None,
        };
        // The trim stands for the edge no closer than the edge's stated accuracy.
        for e in f.uses().map(scx_brep::Use::edge) {
            let Some(stated) = e.accuracy().map(|r| r.acc.length()) else {
                continue;
            };
            if scx_bodyq::edge_distance(made, e.id(), p, budget, cx.stop).ok()? <= stated {
                return None;
            }
        }
        Some(inside)
    };
    let mut off = true;
    for f in on {
        match side(f) {
            Some(true) => return Some(true),
            Some(false) => {}
            None => off = false,
        }
    }
    off.then_some(false)
}

/// Whether the edge `e` comes inside `face`, off its boundary: `Some(true)` with a point of it
/// there, `Some(false)` where boxes of its stretches show it clear of the face's box, `None` where
/// neither is found.
fn enters(
    body: &Brep,
    face: scx_brep::Face<'_>,
    e: &EdgeShape,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Option<bool> {
    /// The points tried before it is left unknown: an effort bound, no tolerance.
    const TRIES: usize = 32;
    let EdgeShape::Curve { curve, interval } = e else {
        return None;
    };
    let near = face.bounding_box()?;
    let (lo, hi) = (near.min(), near.max());
    let mut stretches = std::collections::VecDeque::from([[interval.min(), interval.max()]]);
    let mut tried = 0;
    while let Some([a, b]) = stretches.pop_front() {
        let at = curve.enclose_over(a, b);
        if at.x.hi < lo.x
            || at.x.lo > hi.x
            || at.y.hi < lo.y
            || at.y.lo > hi.y
            || at.z.hi < lo.z
            || at.z.lo > hi.z
        {
            continue;
        }
        if tried == TRIES {
            return None;
        }
        tried += 1;
        let mid = 0.5 * (a + b);
        if scx_bodyq::face_interior(body, face.id(), curve.point(mid), budget, cx.stop).ok()? {
            return Some(true);
        }
        stretches.extend([[a, mid], [mid, b]]);
    }
    Some(false)
}

/// Whether the edge `e` runs along the edges `by`, end to end, at least one of them with a stretch
/// of it in common, however short it is: over the stretches of its own
/// curve they hold, or, a line's, over the lines on it within `tol` (two pieces' lines made one
/// keep neither's record).
fn runs_on(e: &EdgeShape, by: &[impl Borrow<EdgeShape>], tol: f64) -> bool {
    let by = || by.iter().map(Borrow::borrow);
    let EdgeShape::Curve { curve, interval } = e else {
        return by().any(|x| matches!(x, EdgeShape::Collapsed));
    };
    let (stretches, slack) = shared(curve, *interval, by(), tol);
    covered(&stretches, slack, *interval)
}

/// Whether the `stretches`, in order, leave no gap over `slack` in `interval`.
fn covered(stretches: &[[f64; 2]], slack: f64, interval: Extent1d) -> bool {
    let reached = stretches.iter().fold(interval.min(), |at, s| {
        if s[0] <= at + slack { at.max(s[1]) } else { at }
    });
    !stretches.is_empty() && reached >= interval.max() - slack
}

/// The stretches of `curve` over `interval` that the edges `by` run along ([`runs_on`]), in order, by its own parameter, and the slack of
/// that parameter.
fn shared<'a>(
    curve: &Curve,
    interval: Extent1d,
    by: impl IntoIterator<Item = &'a EdgeShape>,
    tol: f64,
) -> (Vec<[f64; 2]>, f64) {
    // The stretch of `e`'s own parameter another edge covers, and the parameter's slack.
    let (at, slack) = match curve {
        Curve::Line(l) => {
            let run = l.point(1.0) - l.point(0.0);
            (Some((l.point(0.0), run)), tol / run.length())
        }
        _ => (None, 1e-9 * interval.length()),
    };
    let mut stretches: Vec<[f64; 2]> = by
        .into_iter()
        .filter_map(|x| {
            let EdgeShape::Curve {
                curve: own,
                interval: over,
            } = x
            else {
                return None;
            };
            if own == curve {
                return Some([over.min(), over.max()]);
            }
            let ((o, run), Curve::Line(_)) = (at?, own) else {
                return None;
            };
            let ends = [own.point(over.min()), own.point(over.max())];
            let on = |p: Point3| (p - o).cross(run).length() <= tol * run.length();
            let along = |p: Point3| (p - o).dot(run) / run.dot(run);
            let [a, b] = ends.map(along);
            ends.into_iter().all(on).then(|| [a.min(b), a.max(b)])
        })
        .collect();
    // An edge that only touches its end is no part of it.
    stretches.retain(|s| s[1].min(interval.max()) > s[0].max(interval.min()));
    stretches.sort_by(|a, b| a[0].total_cmp(&b[0]));
    (stretches, slack)
}

/// The faces of a body's outside that share a surface and have the material on the same side of it, and the edges that bound them all
/// together: those with another face, or none, on a side.
struct OneSurface<'a> {
    faces: Vec<scx_brep::Face<'a>>,
    /// Each with the accuracy it states.
    bounds: Vec<(&'a EdgeShape, f64)>,
    /// The uses of their edges: what one look at all of these faces goes over.
    uses: usize,
}

/// How near two things of a body and of its shell lie that are one but for rounding: a ten thousandth of the resolution. What is
/// farther apart may be two, as a wall and the face it all but touches.
fn to_rounding(body: &Brep) -> Resolution {
    Resolution::new(body.resolution().zone() * 1e-4).unwrap_or_else(|| body.resolution())
}

/// `found`, if the query answered; a spent budget and a stop are no missing answer.
fn told<T, E>(
    found: Result<T, E>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<T>, OffsetError> {
    pay(budget, 0, cx.stop)?;
    Ok(found.ok())
}

/// Whether `f`, and the face `g` of `other` on the same surface, have the material on the same side: by the normals out of it at a point
/// inside `f`, as two records of one surface may run opposite ways. `false` where that is not told.
fn one_way(
    f: scx_brep::Face<'_>,
    (other, g): (&Brep, FaceId),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    let same = settled(f, |uv| {
        let out = *f.surface().normal(uv, [Approach::Above; 2])? * crate::margin::outward_sign(f);
        let p = f.surface().point(uv);
        let there = scx_bodyq::outward_normal_near(other, g, p, budget, cx.stop).ok()??;
        Some(out.dot(there) > 0.0)
    });
    pay(budget, 0, cx.stop)?;
    Ok(same == Some(true))
}

/// Those of `faces`, faces of the shell `made` of `body`, not shown to be the body's outside ([`on_outside`]); `own` are all of the
/// body's faces.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
fn cavity_walls<'a>(
    body: &'a Brep,
    own: impl Iterator<Item = scx_brep::Face<'a>>,
    made: &'a Brep,
    faces: impl Iterator<Item = scx_brep::Face<'a>>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<FaceId>, OffsetError> {
    let sides = by_surface(body, own, budget, cx)?;
    let mut walls = Vec::new();
    for f in faces {
        pay(budget, 1, cx.stop)?;
        if !on_outside(body, &sides, made, f, budget, cx)? {
            walls.push(f.id());
        }
    }
    Ok(walls)
}

/// Those of the faces `own` of `body` that are its outside, by surface and by the side the material is on. A unit for each look at a surface and
/// at an edge's use.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
fn by_surface<'a>(
    body: &'a Brep,
    own: impl Iterator<Item = scx_brep::Face<'a>>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<OneSurface<'a>>, OffsetError> {
    let Some(over) = body.bounding_box() else {
        return Ok(Vec::new());
    };
    let fine = to_rounding(body);
    let mut groups: Vec<Vec<scx_brep::Face<'a>>> = Vec::new();
    for f in own {
        pay(budget, 1 + groups.len(), cx.stop)?;
        if !crate::extinct::one_sided(body, f.id()) {
            continue;
        }
        let mut at = None;
        for (i, g) in groups.iter().enumerate() {
            if let Some(g) = g.first()
                && scx_surface::same_surface(f.surface(), g.surface(), &over, fine)
                && one_way(f, (body, g.id()), budget, cx)?
            {
                at = Some(i);
                break;
            }
        }
        match at.and_then(|i| groups.get_mut(i)) {
            Some(g) => g.push(f),
            None => groups.push(vec![f]),
        }
    }
    let mut out = Vec::with_capacity(groups.len());
    for faces in groups {
        let ids: BTreeSet<FaceId> = faces.iter().map(|f| f.id()).collect();
        let mut seen = BTreeSet::new();
        let (mut bounds, mut uses) = (Vec::new(), 0);
        for f in &faces {
            for e in f.uses().map(scx_brep::Use::edge) {
                pay(budget, 1, cx.stop)?;
                uses += 1;
                let within = e.fins().count() > 1 && e.fins().all(|x| ids.contains(&x.face));
                if !within && seen.insert(e.id()) {
                    let stated = e.accuracy().map_or(0.0, |r| r.acc.length().mm());
                    bounds.push((e.shape(), stated));
                }
            }
        }
        out.push(OneSurface {
            faces,
            bounds,
            uses,
        });
    }
    Ok(out)
}

/// Whether all of `face`, a face of the shell `made` of `body`, is shown to lie on the outside of `body`, so that none of it is a wall
/// of the cavity. `sides` are the faces of that outside by surface and side ([`by_surface`]). An id is no proof: a wall in the plane of
/// an outside face may be one face with it.
///
/// Shown is: the two are one surface but for rounding, with the material on the same side, a point inside `face` is on the body's
/// faces there, and no edge that bounds these comes inside `face`, as one must where some of `face` is off them. Along each such edge a
/// point off `face` clears what is nearer to it than `face` is, or what keeps to one side of the lines of its nearer edges ([`beside_line`]). A stretch needs no such point only where an edge of
/// `face` runs on it, or where it is a point of `face`'s own boundary, both but for rounding ([`to_rounding`]).
///
/// `false` too where it is not told: such a face counts as a wall, and the distance to more walls is no greater.
///
/// perf: a few points for each edge of the body on that surface, only for a face with a point on the body's own; every look is paid.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
fn on_outside(
    body: &Brep,
    sides: &[OneSurface<'_>],
    made: &Brep,
    face: scx_brep::Face<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    /// The points tried before it is left unknown: an effort bound, no tolerance.
    const TRIES: usize = 4096;
    let Some(over) = body.bounding_box() else {
        return Ok(false);
    };
    if !crate::extinct::one_sided(made, face.id()) {
        return Ok(false);
    }
    let fine = to_rounding(body);
    let mut on = None;
    for side in sides {
        pay(budget, 1, cx.stop)?;
        if let Some(f) = side.faces.first()
            && scx_surface::same_surface(f.surface(), face.surface(), &over, fine)
            && one_way(face, (body, f.id()), budget, cx)?
        {
            on = Some(side);
            break;
        }
    }
    let Some(on) = on else {
        return Ok(false);
    };
    let seen = settled(face, |uv| {
        pay(budget, on.uses, cx.stop).ok()?;
        on_faces(body, &on.faces, face.surface().point(uv), budget, cx)
    });
    pay(budget, 0, cx.stop)?;
    if seen != Some(true) {
        return Ok(false);
    }
    let (fine, uses) = (fine.zone().mm(), face.uses().count());
    let rim = || face.uses().map(|u| u.edge().shape());
    let mut tried = 0;
    for &(e, stated) in &on.bounds {
        let EdgeShape::Curve { curve, interval } = e else {
            continue;
        };
        pay(budget, 1 + uses, cx.stop)?;
        let of: Vec<_> = rim().collect();
        pay_same_reads(e, &of, budget, cx.stop)?;
        let (run, _) = shared(curve, *interval, rim(), fine);
        let (mut left, mut at) = (Vec::new(), interval.min());
        for [a, b] in run {
            left.push([at, a]);
            at = at.max(b);
        }
        left.push([at, interval.max()]);
        while let Some([a, b]) = left.pop() {
            if a >= b {
                continue;
            }
            if tried == TRIES {
                return Ok(false);
            }
            tried += 1;
            pay(budget, 1 + uses, cx.stop)?;
            let (near, mid) = (curve.enclose_over(a, b), 0.5 * (a + b));
            let p = curve.point(mid);
            let far = [(near.x, p.x), (near.y, p.y), (near.z, p.z)];
            // no point of the stretch is farther from its middle than the farthest corner of its box
            let reach = norm3_upper(far.map(|(over, at)| (over - Ivl::from(at)).mag()));
            // the way to the nearest edge of `face`, whether every edge is clear of the whole stretch, and whether it runs on one
            let (mut gap, mut clear, mut runs) = (f64::INFINITY, true, false);
            for u in face.uses().map(scx_brep::Use::edge) {
                let d = scx_bodyq::edge_distance(made, u.id(), p, budget, cx.stop);
                let Some(d) = told(d, budget, cx)? else {
                    return Ok(false);
                };
                gap = gap.min(d.mm());
                let slack = stated + u.accuracy().map_or(0.0, |r| r.acc.length().mm());
                if d.mm() > reach + slack {
                    continue;
                }
                let (apart, on) = beside_line(curve, [a, b], u.shape(), fine);
                clear &= apart > slack + 1e-3 * fine;
                runs |= on;
            }
            if reach <= fine && gap <= fine || runs {
                continue;
            }
            let foot = scx_bodyq::face_uv(made, face.id(), p, budget, cx.stop);
            let Some(foot) = told(foot, budget, cx)? else {
                return Ok(false);
            };
            // off its surface, or inside it
            if foot.gap.mm() > fine + stated || foot.side == Some(UvSide::Inside) && gap > fine {
                return Ok(false);
            }
            if foot.side == Some(UvSide::Outside) && clear {
                continue;
            }
            // no cut of so little tells more
            if reach <= fine {
                return Ok(false);
            }
            left.extend([[a, mid], [mid, b]]);
        }
    }
    Ok(true)
}

/// How far `curve` over `[a, b]` stays from the line of the edge `u` at least, 0 where that is not told or `u` is no line, and whether all of
/// it runs on `u` to within `fine`. Read at the middle and by how fast the curve leaves the line there: where it touches the
/// line, that is slowly, and a few halvings tell, where balls round its points would need thousands.
///
/// All in intervals rounded outward: the place at the middle, the way in the parameter from that middle, as rounded, to either end, and the
/// curve's derivative over the whole stretch, coordinate by coordinate. So where the parameter's own steps are coarse the distance is told
/// as less, never as more.
fn beside_line(curve: &Curve, [a, b]: [f64; 2], u: &EdgeShape, fine: f64) -> (f64, bool) {
    let EdgeShape::Curve {
        curve: line @ Curve::Line(_),
        interval,
    } = u
    else {
        return (0.0, false);
    };
    let at = |t: f64| line.enclose_over(t, t);
    let start = at(interval.min());
    let run = at(interval.max()) - start;
    let length = |v: Vec3<Ivl>| (v.x.square() + v.y.square() + v.z.square()).sqrt();
    let long = length(run);
    if !long.is_finite() || long.lo <= fine {
        return (0.0, false);
    }
    let mid = 0.5 * (a + b);
    let way = Ivl::new(
        Ivl::difference(a, mid).lo.min(0.0),
        Ivl::difference(b, mid).hi.max(0.0),
    );
    let from = curve.enclose_over(mid, mid) - start;
    let [d] = curve.enclose_jet_over(a, b).d;
    // the way from the line, times its length, and the way along it, also times that, anywhere on the stretch: at the middle, and
    // by the mean value theorem in each coordinate no more than the derivative's range on top
    let off = length(from.cross(run) + d.cross(run) * way) / long;
    let along = (from.dot(run) + d.dot(run) * way) / long;
    if !off.is_finite() || !along.is_finite() {
        return (0.0, false);
    }
    let on = off.hi <= fine && along.lo >= -fine && along.hi <= long.lo + fine;
    (off.lo.max(0.0), on)
}

/// What a shell made behind a face it was asked to open and left whole ([`behind`]).
enum Behind {
    /// A wall of the face's own.
    Wall,
    /// No wall of its own.
    Nothing,
    /// Not known.
    Unknown,
}

/// The surface the wall `t` of `f` lies on; `None` for a net, whose offset is fitted afresh by each call, and for a
/// face thinner than its wall (a round smaller than it).
fn wall_of(
    f: scx_brep::Face<'_>,
    t: f64,
    res: Resolution,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Option<Surface> {
    if matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_)) {
        return None;
    }
    let along = Length::from_mm(t * crate::margin::outward_sign(f));
    let aim = res.approx().mm();
    let made = crate::surface::offset_over(f.surface(), along, || f.uv_box(), aim, budget, cx.stop);
    made.ok().map(|o| o.surface)
}

/// What `made`, the shell of `body` by `t`, holds on the offset of its open face `face`. Read
/// for a plane, cylinder, cone, sphere or torus; a net's offset is fitted afresh by each call,
/// so none is known again. A wall there may be another's where a face of the body lies there.
/// Where the offset of one that was to have a wall does, it is this face's if it stands behind a
/// point inside it, by its trim ([`on_faces`]): a neighbour's wall that ends there does not.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
fn behind(
    body: &Brep,
    open: &BTreeSet<FaceId>,
    face: FaceId,
    t: f64,
    made: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Behind, OffsetError> {
    let (Some(over), Some(asked)) = (body.bounding_box(), body.face(face)) else {
        return Ok(Behind::Unknown);
    };
    let res = body.resolution();
    let wall = wall_of(asked, t, res, budget, cx);
    pay(budget, made.faces().len() + body.faces().len(), cx.stop)?;
    let Some(wall) = wall else {
        return Ok(Behind::Unknown);
    };
    let there = |s: &Surface| scx_surface::same_surface(s, &wall, &over, res);
    let walls: Vec<_> = made.faces().filter(|w| there(w.surface())).collect();
    if walls.is_empty() {
        return Ok(Behind::Nothing);
    }
    if body.faces().any(|f| there(f.surface())) {
        return Ok(Behind::Unknown);
    }
    let mut shared = false;
    for f in body.faces().filter(|f| !open.contains(&f.id())) {
        let own = wall_of(f, t, res, budget, cx);
        pay(budget, 1, cx.stop)?;
        if own.is_some_and(|s| there(&s)) {
            shared = true;
            break;
        }
    }
    if !shared {
        return Ok(Behind::Wall);
    }
    // Another face was to have a wall there too (the other half of a flat): whether one stands
    // behind this face is read at a point inside it.
    let within = settled(asked, |uv| {
        let n = asked.surface().normal(uv, [Approach::Above; 2])?;
        let at = asked.surface().point(uv) + *n * (t * crate::margin::outward_sign(asked));
        on_faces(made, &walls, at, budget, cx)
    });
    pay(budget, 0, cx.stop)?;
    Ok(if within == Some(true) {
        Behind::Wall
    } else {
        Behind::Unknown
    })
}

/// [`OffsetError::NoRoom`] where the room test of an inward shell's `wall` (> 0) shows no
/// cavity ([`crate::room::shell_room`], the pin's `shell_wall_room_of_proved` as `shell_with`
/// asks it, row `PF4924`): the wall, the depth a witness needed and the deepest point the
/// search reached. `None` where it shows room, claims nothing, or reached a point deep enough
/// whose certificate failed (an unproved `NotShown`: the pin's own certificate may pass
/// there, as for a face moved in, `crate::join`'s `no_room`).
///
/// The pin runs the test before it builds and refuses on it; here only a shell already refused
/// reads it, so no shell that builds pays for it or is refused for it. One search, no shell
/// built (PR #16's bisection over whole shells, 14-64x on these refusals, was left out).
///
/// # Errors
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`] from the search.
fn no_room(
    body: &Brep,
    open: &[FaceId],
    wall: f64,
    cx: &Cx<'_>,
) -> Result<Option<OffsetError>, OffsetError> {
    let mut budget = cx.budget();
    // perf: the room search (closest-point solves from up to 2048 samples) runs only here, on
    // an inward shell already refused; measured in the PF4924 slice report.
    Ok(
        match crate::room::shell_room(body, open, wall, &mut budget, cx.stop)? {
            Some(crate::room::WallRoom::NotShown {
                needs,
                deepest,
                unproved: false,
            }) => Some(OffsetError::NoRoom {
                wall: Length::from_mm(wall),
                needs: Length::from_mm(needs),
                deepest: deepest.map(Length::from_mm),
            }),
            _ => None,
        },
    )
}

/// The faces asked open.
///
/// # Errors
///
/// [`OffsetError::Faces`] for one not in `body` or given twice.
fn asked_open(body: &Brep, open: &[FaceId]) -> Result<BTreeSet<FaceId>, OffsetError> {
    let mut opened: BTreeSet<FaceId> = BTreeSet::new();
    for &f in open {
        if body.face(f).is_none() {
            return Err(OffsetError::Faces(OffsetFacesError::NoFace { face: f }));
        }
        if !opened.insert(f) {
            return Err(OffsetError::Faces(OffsetFacesError::Repeated { face: f }));
        }
    }
    Ok(opened)
}

/// What an inward shell's cavity is cut from, where that is not the body the cavity is made of:
/// the body as given, the open faces [`one_opening`] joins still in their pieces (row `PF7489`;
/// the pin's `open_splits::join`, whose joined copy is the cavity's alone).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Outer<'a> {
    /// The body the cavity is cut from, and the faces of it asked open.
    pub(crate) body: &'a Brep,
    pub(crate) opened: &'a BTreeSet<FaceId>,
    /// The changes from `body` to the body the cavity is made of; `None` where they are one.
    pub(crate) joined: Option<&'a Changes>,
}

impl<'a> Outer<'a> {
    /// `body` itself, its faces `opened` open.
    pub(crate) const fn own(body: &'a Brep, opened: &'a BTreeSet<FaceId>) -> Self {
        Self {
            body,
            opened,
            joined: None,
        }
    }
}

/// [`shell`] past its up-front refusals: the cavity made with the open face's pieces joined, and
/// cut from the body as it is.
pub(crate) fn hollowed_once_or_twice(
    body: &Brep,
    open: &[FaceId],
    nets: Option<&BTreeSet<FaceId>>,
    (thickness, join): (Length, Join),
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    // A dome or round in several faces opens as one (`one_opening`).
    let Some((whole, joined)) = one_opening(body, open, nets, cx)? else {
        return seams_tried(body, open, thickness, join, None, cx);
    };
    let of = |whole: &Brep| -> Vec<FaceId> {
        open.iter()
            .copied()
            .filter(|&f| whole.face(f).is_some())
            .collect()
    };
    let left = of(&whole);
    let mut done = if thickness.mm() < 0.0 {
        let opened: BTreeSet<FaceId> = open.iter().copied().collect();
        let outer = Outer {
            body,
            opened: &opened,
            joined: Some(&joined),
        };
        seams_tried(&whole, &left, thickness, join, Some(outer), cx)?
    } else {
        // Outward the body is what is cut away: the rim is the grown body's, and nothing of the
        // open face is left to keep a split.
        let done = shell(&whole, &left, thickness, join, cx)?;
        let changes = joined.clone().then(done.changes, &done.body, |o| o);
        Done::new(done.body, changes, done.report)
    };
    // What is said of the one face is said of each piece asked open that it is made of.
    let faces = &joined.faces;
    let pieces = |f: FaceId| {
        open.iter()
            .copied()
            .filter(move |&p| p != f && faces.kept(p).contains(&f))
    };
    let said: Vec<Warning> = done
        .report
        .warnings
        .iter()
        .filter_map(|w| match w.entity {
            Entity::Face(f) => Some(pieces(f).map(|p| Warning {
                entity: Entity::Face(p),
                kind: w.kind,
            })),
            _ => None,
        })
        .flatten()
        .filter(|w| !done.report.warnings.contains(w))
        .collect();
    done.report.warnings.extend(said);
    done.report.warnings.sort();
    Ok(done)
}

/// [`shell`] with the seams cleared, and the pin's retry with the seams clear of their rims'
/// features, then with its spheres placed about their rims' axes; the cavity cut from `outer`
/// where given, else from `body`.
fn seams_tried(
    body: &Brep,
    open: &[FaceId],
    thickness: Length,
    join: Join,
    outer: Option<Outer<'_>>,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let (mark, tried) = (cx.scratch.owed_mark(), Tried::new(cx));
    cx.rest_on_poles(body);
    let on = |cleared: Option<crate::seams::Cleared>, cx: &mut Cx<'_>| match (cleared, outer) {
        (None, _) => hollow(body, open, thickness, join, outer, cx),
        (Some(cleared), None) => {
            let done = hollow(&cleared.body, open, thickness, join, None, cx)?;
            Ok(crate::seams::back(cleared, done, cx))
        }
        // Cut from a body whose own seams were not turned: nothing to turn back.
        (Some(cleared), Some(outer)) => {
            let turned = cleared.changes().clone();
            let joined = match outer.joined {
                Some(joined) => joined.clone().then(turned, &cleared.body, |o| o),
                None => turned,
            };
            let outer = Outer {
                joined: Some(&joined),
                ..outer
            };
            hollow(&cleared.body, open, thickness, join, Some(outer), cx)
        }
    };
    let refusal = match on(crate::seams::clear(body, cx), cx) {
        Err(e) => e,
        done => return done.map(|done| owing(done, cx, mark)),
    };
    let cleared = seam_may_cause(body, &refusal, |_| true)
        .then(|| crate::seams::clear_features(body, cx))
        .flatten()
        .filter(|c| seam_may_cause(body, &refusal, |f| c.moved_end(f)));
    // The pin's retry with the seams clear of their rims' features (RD51, PF1259): what it
    // builds owes `Owed::PinRetry`.
    if let Some(cleared) = cleared {
        match tried.next(0, cx, |cx| on(Some(cleared), cx)) {
            // as below: stopped or out of budget it says nothing of the shell
            Err(e) if e.out_of_work() => {
                return Err(OffsetError::of_spent(e.kind()).unwrap_or(e));
            }
            Err(_) => {}
            Ok(done) => {
                cx.scratch.owe(Owed::PinRetry, None);
                return Ok(owing(done, cx, mark));
            }
        }
    }
    if matches!(refusal.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted) {
        return Err(refusal);
    }
    // A dome taken to be run on that could not be (`crate::capped`) is the answer: no other
    // placing of the body's spheres may stand in for it.
    if let OffsetError::Local(LocalError::Defect(LocalDefect::Cap { .. })) = refusal {
        return Err(refusal);
    }
    // The pin's last retry, from the input body again: each sphere whose rims run round
    // another axis placed about it (`shell_with_rim_clearance`, `Clearance::SpherePoles`,
    // solidcraft#31454; RD102, PF4928): what it builds owes `Owed::PinRetry`. The pin keeps
    // that shell only where its full check passes, for a ball on a block's corner whose rim
    // runs round no one axis; here such a rim is not placed at all (`poles_off_rims` takes
    // circular rims about one direction), so the first refusal stands for it, as in the pin.
    let Some(placed) = crate::seams::poles_placed(body, cx).map_err(OffsetError::of_read)? else {
        return Err(refusal);
    };
    match tried.next(0, cx, |cx| on(Some(placed), cx)) {
        // stopped or out of budget it says nothing of the shell, and that is told
        Err(e) if e.out_of_work() => Err(OffsetError::of_spent(e.kind()).unwrap_or(e)),
        Err(_) => Err(refusal),
        Ok(done) => {
            cx.scratch.owe(Owed::PinRetry, None);
            Ok(owing(done, cx, mark))
        }
    }
}

/// `done` with the retries noted since `mark` recorded on its body, and its warnings of
/// those a body could not hold.
fn owing(mut done: Done<Shelled>, cx: &mut Cx<'_>, mark: scx_brep::op::OwedMark) -> Done<Shelled> {
    done.changes = one_operand(core::mem::take(&mut done.changes));
    done.settle(cx.scratch, mark);
    done
}

/// `made` noted as scx's own retry where it built ([`Owed::ScxRetry`], RD54, PF1221): a
/// route [`hollow`] took after the faces' offset refused, or the Boolean after the direct
/// writer's faces passed through each other. Removal (RD54): choose the route up front,
/// from the body and the wall, before any offset runs.
fn fell_back(
    made: Result<Done<Shelled>, OffsetError>,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    if made.is_ok() {
        cx.scratch.owe(Owed::ScxRetry, None);
    }
    made
}

/// The work of attempts made one after another, for the budget of the next. A scratch counts what was
/// charged in it and what no report carries, and the two overlap: of a stretch that tells no more,
/// at least the larger was done.
pub(crate) struct Tried {
    /// What no report carried at the start.
    start: u64,
    /// The scratch's two counts at the end of what `done` holds.
    since: (u64, u64),
    done: u64,
}

/// The work of attempts that were refused ([`Tried::refused`]).
#[derive(Clone, Copy)]
struct Refused {
    spent: u64,
    /// The part of it that is noted in the scratch as in no report, and what that count was before it.
    lost: u64,
    start: u64,
}

impl Refused {
    /// `done`, made after them, with their work in its report; the scratch has it no more as in none.
    fn told(self, mut done: Done<Shelled>, cx: &mut Cx<'_>) -> Done<Shelled> {
        let all = cx.scratch.take_unreported(self.start);
        cx.scratch.note_unreported(all.saturating_sub(self.lost));
        done.report.extend(Report::empty(self.spent));
        done
    }
}

impl Tried {
    pub(crate) fn new(cx: &Cx<'_>) -> Self {
        Self {
            start: cx.scratch.unreported(),
            since: (cx.scratch.charged(), cx.scratch.unreported()),
            done: 0,
        }
    }

    /// This, with `read` units of what was charged since left to their reader to tell.
    const fn without(mut self, read: u64) -> Self {
        self.since.0 = self.since.0.saturating_add(read);
        self
    }

    /// The attempts up to now, refused all of them.
    fn refused(&self, cx: &Cx<'_>) -> Refused {
        Refused {
            spent: self.work(cx),
            lost: cx.scratch.unreported().saturating_sub(self.start),
            start: self.start,
        }
    }

    /// `f`, the next attempt after refused ones, on what they and `also`, work that a report `f` starts from tells, left of
    /// the grant. Where it builds, their work is told with it.
    ///
    /// # Errors
    ///
    /// `f`'s; [`OffsetError::Exhausted`] where nothing is left. Their work stays noted in the scratch.
    fn next(
        &self,
        also: u64,
        cx: &mut Cx<'_>,
        f: impl FnOnce(&mut Cx<'_>) -> Result<Done<Shelled>, OffsetError>,
    ) -> Result<Done<Shelled>, OffsetError> {
        let refused = self.refused(cx);
        let done = on_the_rest(refused.spent.saturating_add(also), cx, f)?;
        Ok(refused.told(done, cx))
    }

    /// [`Self::next`] of an attempt that may decline.
    fn next_if(
        &self,
        cx: &mut Cx<'_>,
        f: impl FnOnce(&mut Cx<'_>) -> Result<Option<Done<Shelled>>, OffsetError>,
    ) -> Result<Option<Done<Shelled>>, OffsetError> {
        let refused = self.refused(cx);
        let done = on_the_rest(refused.spent, cx, f)?;
        Ok(done.map(|done| refused.told(done, cx)))
    }

    /// The work up to now.
    fn work(&self, cx: &Cx<'_>) -> u64 {
        let charged = cx.scratch.charged().saturating_sub(self.since.0);
        let lost = cx.scratch.unreported().saturating_sub(self.since.1);
        self.done.saturating_add(charged.max(lost))
    }

    /// [`Self::next_if`] of an attempt that tells all it did ([`Self::told`]).
    pub(crate) fn next_told(
        &mut self,
        cx: &mut Cx<'_>,
        f: impl FnOnce(&mut u64, &mut Cx<'_>) -> Result<Option<Done<Shelled>>, OffsetError>,
    ) -> Result<Option<Done<Shelled>>, OffsetError> {
        let refused = self.refused(cx);
        let done = on_the_rest(refused.spent, cx, |cx| self.told(cx, f))?;
        Ok(done.map(|done| refused.told(done, cx)))
    }

    /// `f`, an attempt that tells all it did.
    fn told<T>(&mut self, cx: &mut Cx<'_>, f: impl FnOnce(&mut u64, &mut Cx<'_>) -> T) -> T {
        let mut done = self.work(cx);
        let made = f(&mut done, cx);
        *self = Self {
            start: self.start,
            done,
            ..Self::new(cx)
        };
        made
    }
}

/// `f` on what `spent` leaves of the grant.
///
/// # Errors
///
/// `f`'s; [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
pub(crate) fn on_the_rest<T>(
    spent: u64,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> Result<T, OffsetError>,
) -> Result<T, OffsetError> {
    let mut budget = cx.budget();
    budget.record(spent);
    pay(&mut budget, 0, cx.stop)?;
    cx.metered(&mut budget, f)
}

/// `f` on what a reading of `read` units leaves of the grant, the reading told with what `f` makes. Where
/// `f` fails, no report carries it.
///
/// # Errors
///
/// As [`on_the_rest`].
pub(crate) fn after_reading<K: scx_brep::op::NoSkips>(
    read: u64,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> Result<Done<K>, OffsetError>,
) -> Result<Done<K>, OffsetError> {
    let mut done = on_the_rest(read, cx, f).inspect_err(|_| cx.scratch.note_unreported(read))?;
    done.report.extend(Report::empty(read));
    Ok(done)
}

/// `body` with the open faces that meet on one sphere, cylinder or net merged into one, and
/// the changes of it; `None` where no two do. The wall's rim on an open dome or round is where
/// the wall's offset meets its surface, wherever on it that is, so a split of the face must not
/// decide it: with the faces apart, the face the wall ends at would be the only one it is
/// carried onto (the pin's `open_splits::join`, solidcraft#33991; cylinders since row `PF7356`, nets
/// since `PF7670`: [`one_nets`]).
/// Inward only the cavity is made of it: what is left of the face keeps its split ([`Outer`]). A
/// ball's pieces between rims that are circles are joined whole with its own seam laid again
/// ([`scx_local::ball_in_one`], row `PF7876`): merged one by one, a dome in halves and then across
/// kept a zigzag of their edges for its seam.
///
/// # Errors
///
/// [`OffsetError::Local`] where such a ball's pieces were taken and the join, or the body with them
/// joined, then failed: never `None`, which would shell the body with them apart.
fn one_opening(
    body: &Brep,
    open: &[FaceId],
    nets: Option<&BTreeSet<FaceId>>,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, OffsetError> {
    let ball = |f: FaceId| {
        let on_net = nets.is_some_and(|n| n.contains(&f));
        open.contains(&f)
            .then(|| body.face(f))
            .flatten()
            .map(scx_brep::Face::surface)
            .filter(|s| on_net || matches!(s, Surface::Sphere(_) | Surface::Cylinder(_)))
    };
    let splits = open.iter().any(|&f| {
        ball(f).is_some_and(|s| {
            body.face(f).is_some_and(|face| {
                face.uses().any(|u| {
                    u.edge()
                        .fins()
                        .any(|fin| fin.face != f && ball(fin.face) == Some(s))
                })
            })
        })
    });
    if !splits {
        return Ok(None);
    }
    // The vertices the split leaves on the dome's rim go with it: left there, the wall's new
    // rim would have to pass them one by one.
    let split = |v: scx_brep::Vertex<'_>| {
        v.edges()
            .any(|e| e.fins().all(|fin| ball(fin.face).is_some()))
    };
    let kept: BTreeSet<EdgeId> = body
        .edges()
        .filter(|e| {
            let rim = e.fins().any(|fin| ball(fin.face).is_some());
            e.fins().any(|fin| ball(fin.face).is_none())
                && !(rim && (split(e.start()) || split(e.end())))
        })
        .map(scx_brep::Edge::id)
        .collect();
    let mut draft = body.edit();
    // Across the split first, so that the sphere's own seam is what is left where one edge of
    // several has to be: a seam that runs aslant, or ends on the wall's new rim, would be in
    // the rim's way.
    let mut merged = false;
    // whether a ball's pieces were taken whole: the body is then the joined one, or an error
    let mut whole = false;
    let mut seen: BTreeSet<FaceId> = BTreeSet::new();
    for &f in open {
        let Some(sphere @ Surface::Sphere(_)) = ball(f) else {
            continue;
        };
        if seen.contains(&f) {
            continue;
        }
        let mut pieces = BTreeSet::new();
        let mut next = vec![f];
        while let Some(face) = next.pop() {
            if pieces.insert(face) {
                let uses = body.face(face).into_iter().flat_map(scx_brep::Face::uses);
                next.extend(
                    uses.flat_map(|u| u.edge().fins().map(|fin| fin.face))
                        .filter(|&n| ball(n) == Some(sphere)),
                );
            }
        }
        if pieces.len() > 1 {
            whole |= scx_local::ball_in_one(&mut draft, &pieces, cx).map_err(OffsetError::Local)?;
        }
        seen.extend(pieces);
    }
    for e in body.edges().filter(|e| !kept.contains(&e.id())) {
        let across: Vec<Point2> = e
            .fins()
            .filter(|fin| ball(fin.face).is_some())
            .filter_map(|fin| draft.face(fin.face))
            .flat_map(|f| f.record().loops.iter().flat_map(|l| &l.uses))
            .filter(|u| u.edge == e.id())
            .filter_map(|u| match &u.geom {
                UseGeom::Pcurve { curve, interval } => Some(curve.point(interval.mid())),
                UseGeom::Point(_) => None,
            })
            .collect();
        let seam = across
            .first()
            .is_some_and(|p| across.iter().any(|q| (*q - *p).length() > 1e-7));
        if !seam && draft.edge(e.id()).is_some() {
            merged |= draft.merge_faces_across(e.id(), &kept, cx.doc).is_ok();
        }
    }
    let healed = match draft.heal(&kept, cx.doc) {
        Ok(healed) => healed,
        Err(absent) if whole => return Err(unjoined(LocalDefect::Absent(absent))),
        Err(_) => return Ok(None),
    };
    if !whole && !merged && healed.faces.is_empty() {
        return Ok(None);
    }
    // The rim's pieces beside a stretched round are two curves, each over its own window, which the
    // heal does not join: what the split cut is one curve again.
    if let Some(on) = nets {
        let ends: BTreeSet<VertexId> = body
            .edges()
            .filter(|e| e.fins().all(|fin| on.contains(&fin.face)))
            .flat_map(|e| [e.start().id(), e.end().id()])
            .collect();
        for v in ends {
            if draft.vertex(v).is_some_and(|x| x.edges().count() == 2) {
                // one refused leaves its vertex on the rim, as the heal does
                let _joined = draft.join_curves_at(v, cx.doc);
            }
        }
    }
    match draft.finish(cx.doc) {
        Ok(made) => Ok(Some(made)),
        Err(un) if whole => Err(unjoined(LocalDefect::Finish(un.cause))),
        Err(_) => Ok(None),
    }
}

/// The error of a ball whose pieces were taken to be joined ([`one_opening`]) and could not be.
const fn unjoined(cause: LocalDefect) -> OffsetError {
    OffsetError::Local(LocalError::Defect(cause))
}

/// `body`'s open faces on nets that go on one another across the edges between them, each such
/// group put on one net, the first face's run on over the others, and those faces; `None`
/// where there is none (row `PF7670`). A round split in two and then stretched has a net for each
/// piece, over its own window of the one surface: the two records differ, the surface does not,
/// proved and not sampled ([`scx_blend::OneNet`]). The pin reads each net as its cylinder and
/// compares those (`same_analytic_surface`); a net that is no cylinder it leaves split. A net that
/// `is_ball` is left to [`one_balls`].
fn one_nets(
    body: &Brep,
    open: &[FaceId],
    is_ball: impl Fn(FaceId) -> bool,
    cx: &Cx<'_>,
) -> Option<(Brep, BTreeSet<FaceId>)> {
    let net = |f: FaceId| {
        open.contains(&f)
            && !is_ball(f)
            && body
                .face(f)
                .is_some_and(|x| matches!(x.surface(), Surface::Nurbs(_)))
    };
    let across = |f: FaceId| -> BTreeSet<FaceId> {
        let uses = body.face(f).into_iter().flat_map(scx_brep::Face::uses);
        uses.flat_map(|u| u.edge().fins().map(|fin| fin.face).collect::<Vec<_>>())
            .filter(|&g| g != f && net(g))
            .collect()
    };
    let seeds: BTreeSet<FaceId> = open.iter().copied().filter(|&f| net(f)).collect();
    let mut on: BTreeSet<FaceId> = BTreeSet::new();
    let mut draft: Option<Draft> = None;
    // perf: one proof for each open net face beside another and for those before it in the group, on
    // every shell open at two or more
    for f in seeds {
        if on.contains(&f) {
            continue;
        }
        let mut group = vec![f];
        let mut one = None;
        let mut next = 0;
        while let Some(&g) = group.get(next) {
            next += 1;
            for h in across(g) {
                if group.contains(&h) || on.contains(&h) {
                    continue;
                }
                group.push(h);
                match scx_blend::OneNet::of(body, &group) {
                    Some(more) => one = Some(more),
                    None => _ = group.pop(),
                }
            }
        }
        if let Some(one) = one {
            one.put(draft.get_or_insert_with(|| body.edit()))?;
            on.extend(group);
        }
    }
    // surfaces alone are written, so every id is kept; one that does not finish leaves the pieces apart
    let (made, _) = draft?.finish(cx.doc).ok()?;
    Some((made, on))
}

/// `body` with its NURBS faces that are a plane, cone, cylinder or sphere written as that surface
/// ([`with_analytics_repaired`]), and those whose rounded poles were made points for it; `None` where
/// there are none, or geometry promotion is disabled.
fn analytic(body: &Brep, cx: &mut Cx<'_>) -> Result<Option<ReadRepaired>, OffsetError> {
    if !cx.promotes() {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let read = with_analytics_repaired(body, cx.doc, cx.settings.proofs, &mut budget, cx.stop);
    cx.scratch.note_unreported(budget.used());
    read.map_err(|e| unread(&e))
}

/// `body` read as [`analytic`] does, on `budget` and with nothing said of it: for a look alone.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
pub(crate) fn plainly(
    body: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    if !cx.promotes() {
        return Ok(None);
    }
    let read = with_analytics_repaired(body, cx.doc, cx.settings.proofs, budget, cx.stop);
    Ok(read.map_err(|e| unread(&e))?.map(|(read, _)| read))
}

/// The error of a reading of a net that stopped.
fn unread(e: &BooleanError) -> OffsetError {
    match e.kind() {
        ErrorKind::Cancelled => OffsetError::Stopped,
        ErrorKind::Exhausted => OffsetError::Exhausted,
        _ => OffsetError::Defect(OffsetDefect::Geometry),
    }
}

/// How far apart, in shares of the resolution, two open pieces of a ball may lie and be put on one
/// ([`one_balls`]): what their nets may be apart by for one net ([`scx_blend::OneNet`]).
const ONE_BALL: f64 = 1e-3;

/// The faces across the edges of `f` in `body`.
fn beside(body: &Brep, f: FaceId) -> impl Iterator<Item = FaceId> + '_ {
    let uses = body.face(f).into_iter().flat_map(scx_brep::Face::uses);
    uses.flat_map(|u| u.edge().fins().map(|fin| fin.face).collect::<Vec<_>>())
        .filter(move |&g| g != f)
}

/// The spheres the open faces of `body` are that lie beside another open face: a face's own, or the
/// one its net is read as ([`analytic_reading`]) though the face could not be written on it.
fn open_balls(
    body: &Brep,
    open: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<BTreeMap<FaceId, scx_surface::Sphere>, OffsetError> {
    let mut balls = BTreeMap::new();
    let mut budget = cx.budget();
    // perf: one more reading of a net the solid's reading left, only of an open one beside another
    for &f in open {
        let Some(face) = body.face(f) else {
            continue;
        };
        let read = match face.surface() {
            Surface::Sphere(s) => Some(*s),
            net @ Surface::Nurbs(_)
                if cx.promotes() && beside(body, f).any(|g| open.contains(&g)) =>
            {
                match analytic_reading(net, body.resolution(), &mut budget, cx.stop)
                    .map_err(|e| unread(&e))?
                    .map(|r| r.surface)
                {
                    Some(Surface::Sphere(s)) => Some(s),
                    _ => None,
                }
            }
            _ => None,
        };
        balls.extend(read.map(|s| (f, s)));
    }
    cx.scratch.note_unreported(budget.used());
    Ok(balls)
}

/// `body` with each group of its open faces `balls` that are one ball in pieces, a net each read by
/// itself, on one sphere, its first face's by id; `None` where every group is already. The spheres of a
/// group meet across edges and are the same within the resolution: opened apart, each would have the
/// cavity end on it alone, a sound solid of another volume.
///
/// # Errors
///
/// [`ShellWhy::SplitBall`] for a piece that does not go on its group's sphere: its net was read as
/// the ball, but the face could not be written on it; the two are more than [`ONE_BALL`] apart (no
/// point of one is farther from the other than their centres and radii are together); or its loops are
/// not written there exactly or by a proved fit within what its edges state; or its net, its poles made points
/// (`repairs`, whose `within` is made what it is to that sphere), would be past the zone from it.
/// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`] from those fits.
fn one_balls(
    body: &Brep,
    balls: &BTreeMap<FaceId, scx_surface::Sphere>,
    repairs: &mut [(FaceId, Repair)],
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    let mut budget = cx.budget();
    let made = on_one_ball(body, balls, repairs, *cx.doc, |draft, _, on, loops| {
        // proved in every mode: a debt recorded on a piece would go unsaid with the opened face
        let proofs = Proofs::Prove;
        draft.fitted_loops(on, loops, &[], cx.doc, proofs, &mut budget, cx.stop)
    });
    cx.scratch.note_unreported(budget.used());
    made
}

/// What writes a face's loops on another surface ([`Draft::fitted_loops`]).
type Fitted = Result<(Vec<LoopRecord>, Vec<FittedUse>), PcurveWriteError>;

/// [`one_balls`] with `write` for what writes a face's loops on its group's sphere.
fn on_one_ball(
    body: &Brep,
    balls: &BTreeMap<FaceId, scx_surface::Sphere>,
    repairs: &mut [(FaceId, Repair)],
    doc: scx_brep::Document,
    mut write: impl FnMut(&Draft, FaceId, &Surface, &[Vec<(EdgeId, Sense)>]) -> Fitted,
) -> Result<Option<Brep>, OffsetError> {
    let apart = |face: FaceId| {
        OffsetError::Unsupported(OffsetUnsupported::Shell(ShellWhy::SplitBall { face }))
    };
    let Some(over) = body.bounding_box() else {
        return Ok(None);
    };
    let res = body.resolution();
    let on = |s: scx_surface::Sphere| Surface::Sphere(s);
    let same = |a: scx_surface::Sphere, b: scx_surface::Sphere| {
        a.sense() == b.sense() && scx_surface::same_surface(&on(a), &on(b), &over, res)
    };
    let sound = |u: &FittedUse| u.proved && !u.deferred && u.raise.is_none();
    let mut seen: BTreeSet<FaceId> = BTreeSet::new();
    let mut draft: Option<Draft> = None;
    let mut placed = None;
    for (&f, &first) in balls {
        let mut group = BTreeSet::new();
        let mut next = vec![(f, first)];
        while let Some((g, s)) = next.pop() {
            if seen.insert(g) {
                group.insert(g);
                next.extend(
                    beside(body, g)
                        .filter_map(|h| Some((h, *balls.get(&h)?)))
                        .filter(|&(_, t)| same(s, t)),
                );
            }
        }
        if group.len() < 2 {
            continue;
        }
        let sphere = on(first);
        // the whole group is on the one sphere, or none of the shell is made
        for g in group {
            let face = body.face(g).ok_or_else(|| apart(g))?;
            let Surface::Sphere(own) = face.surface() else {
                return Err(apart(g));
            };
            if *own == first {
                continue;
            }
            let off = (own.frame().origin() - first.frame().origin()).length()
                + (own.radius().mm() - first.radius().mm()).abs();
            if off > ONE_BALL * res.zone().mm() {
                return Err(apart(g));
            }
            // the net of a piece with its poles made points is as far from the group's sphere as from its
            // own and that one from the group's, `off` rounded up
            if let Some((_, repair)) = repairs.iter_mut().find(|(f, _)| *f == g) {
                repair.within = (repair.within + off * (1.0 + 16.0 * f64::EPSILON)).next_up();
                if repair.within > res.zone().mm() {
                    return Err(apart(g));
                }
            }
            let loops: Vec<Vec<_>> = (face.record().loops.iter())
                .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
                .collect();
            let draft = draft.get_or_insert_with(|| body.edit());
            let written = match write(draft, g, &sphere, &loops) {
                Ok((written, fits)) if fits.iter().all(sound) => written,
                Err(PcurveWriteError::Fit {
                    cause: FitCause::Exhausted(_),
                    ..
                }) => return Err(OffsetError::Exhausted),
                Err(PcurveWriteError::Fit {
                    cause: FitCause::Stopped,
                    ..
                }) => return Err(OffsetError::Stopped),
                Ok(_) | Err(_) => return Err(apart(g)),
            };
            draft
                .edit_face(g, |rec| {
                    rec.surface = sphere.clone();
                    rec.loops = written;
                })
                .ok_or_else(|| apart(g))?;
            placed.get_or_insert(g);
        }
    }
    let (Some(draft), Some(g)) = (draft, placed) else {
        return Ok(None);
    };
    // surfaces and their pcurves alone are written, so every id is kept
    let (made, _) = draft.finish(&doc).map_err(|_| apart(g))?;
    Ok(Some(made))
}

/// Whether `refusal` can come from where a seam of `body` ends: a seam's end passed on its
/// rim, or faces that no longer close or an edge with no section, where a wrapping face
/// that `turns` is named or bounds the edge.
fn seam_may_cause(body: &Brep, refusal: &OffsetError, turns: impl Fn(FaceId) -> bool) -> bool {
    let wraps = |f: FaceId| turns(f) && body.face(f).is_some_and(crate::seams::wraps);
    match refusal {
        OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
            ReplaceRefusal::SeamPassed { .. },
        ))) => true,
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces, .. }) => {
            faces.iter().any(|&f| wraps(f))
        }
        OffsetError::Local(LocalError::Unsupported(LocalCause::Replace(
            ReplaceUnsupported::Section { edge, .. },
        ))) => body
            .edge(*edge)
            .is_some_and(|e| e.fins().any(|fin| wraps(fin.face))),
        _ => false,
    }
}

/// [`shell`] past its argument checks and seam step: the cavity of `body`, cut from `outer` where
/// given, else from `body`.
pub(crate) fn hollow(
    body: &Brep,
    open: &[FaceId],
    thickness: Length,
    join: Join,
    outer: Option<Outer<'_>>,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    hollow_choosing(body, open, thickness, join, landed, outer, cx)
}

/// [`hollow`] with `choose` for what says which cuts land ([`landed`]).
pub(crate) fn hollow_choosing(
    body: &Brep,
    open: &[FaceId],
    thickness: Length,
    join: Join,
    choose: Choose,
    outer: Option<Outer<'_>>,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    // Every reading of a thread's turns (`crate::thread_bands`) and of the body's features
    // (`crate::features`) on the way, found or not, comes out of one balance, which the shell reports
    // whatever route it took.
    cx.own_budget(|look, cx| {
        let mut done = hollow_on(body, open, thickness, join, choose, outer, look, cx)?;
        done.report.extend(Report::empty(look.used()));
        Ok(done)
    })
}

/// [`hollow_choosing`], the threads' readings out of `look`.
pub(crate) fn hollow_on(
    body: &Brep,
    open: &[FaceId],
    thickness: Length,
    join: Join,
    choose: Choose,
    outer: Option<Outer<'_>>,
    look: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let t = thickness.mm();
    let looked = look.used();
    let tried = Tried::new(cx);
    let pair = pair(body)?;
    let opened = asked_open(body, open)?;
    if body.faces().all(|f| opened.contains(&f.id())) {
        return Err(OffsetError::AllOpen);
    }
    let outer = outer.unwrap_or_else(|| Outer::own(body, &opened));
    // A cavity within the resolution of its axis is gone, decided once from the cavity's size
    // against the resolution, before any offset (row PF3289), for either join (PF3334).
    if let Some(answer) = decided(
        body,
        &opened,
        outer.body,
        outer.opened,
        pair.region,
        t,
        join,
        Some(&mut *cx),
    ) {
        return answer;
    }
    // A thread from end to end whose land the wall takes whole has the cavity of the body with the
    // thread turned off (row `PF11388`, `crate::thread_bands::turned_off`).
    // perf: every shell reads its procedural and net faces for flanks once here.
    if t < 0.0 && join == Join::Extend {
        let work = &mut crate::thread_bands::Work {
            budget: &mut *look,
            stop: cx.stop,
        };
        if let Some(made) = crate::thread_bands::turned_off(body, &opened, thickness, work, cx)? {
            let (plain, left) = (made.done, made.open);
            let report = plain.report;
            let joined = match outer.joined {
                Some(j) => (j.clone()).then(plain.changes.clone(), &plain.body, |o| o),
                None => plain.changes.clone(),
            };
            let outer = Outer {
                joined: Some(&joined),
                ..outer
            };
            let mut done = hollow_on(
                &plain.body,
                &left,
                thickness,
                join,
                choose,
                Some(outer),
                look,
                cx,
            )
            .inspect_err(|_| cx.scratch.note_unreported(report.work))?;
            done.report.extend(report.kind());
            return Ok(done);
        }
    }
    // An inset whose edge passes the opening's plane, the body reaching past it: each side's
    // cavity is made apart and the two united (the pin's `past_opening`, row PF4621),
    // decided up front from the faces' closed forms.
    if t < 0.0
        && join == Join::Extend
        && let Some(done) = crate::past_opening::shell_past_opening(body, &opened, outer, -t, cx)?
    {
        return Ok(done);
    }
    // A drafted prism whose corners' cones the wall uses up, on the way up or whole: the cavity is a
    // drafted extrusion of its own (row `PF12069`), decided up front from the cones' radii.
    if t < 0.0
        && join == Join::Extend
        && let Some(done) = crate::regions::corner_used_up(body, &opened, outer, t, cx)?
    {
        return Ok(done);
    }
    // A round at the rim of a hole through a solid of revolution: the cavity is read in its section,
    // whichever of its faces the wall closes or passes (row `PF12382`).
    if t < 0.0
        && join == Join::Extend
        && let Some(other) = crate::regions::round_at_a_hole(body, &opened, t, cx)?
    {
        return by_boolean(outer, &other, t, Report::empty(0), cx);
    }
    // What those routes read or made for nothing is told with the shell made after them.
    let looked = look.used().saturating_sub(looked);
    tried.next(looked, cx, |cx| {
        hollow_past(
            body, open, &opened, thickness, join, choose, outer, look, cx,
        )
    })
}

/// [`hollow_on`] past the routes that are decided up front: `opened` are the faces `open` names.
fn hollow_past(
    body: &Brep,
    open: &[FaceId],
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    join: Join,
    choose: Choose,
    outer: Outer<'_>,
    look: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let t = thickness.mm();
    let looked = look.used();
    let tried = Tried::new(cx);
    let pair = pair(body)?;
    let asks: Vec<(FaceId, Length)> = body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !opened.contains(f))
        .map(|f| (f, thickness))
        .collect();
    // An inward wall past a round's radius drops the round from the cavity's source, decided
    // from the faces' closed forms (the pin's collapsed-face drop, the `drop` module).
    if t < 0.0 && join == Join::Extend {
        // A plane strip whose inset closes between its rails goes too (the pin's
        // `eliminated_strip`, PF1869: the `strip` module).
        let mut dropped = dropped(body, &asks, cx)?;
        // A flat beside an opening that the wall runs backwards goes too, or the shell is refused
        // (the pin's `beside_opening`, solidcraft#37821, row `PF8954`, `crate::strip::opening`).
        dropped.strips = crate::strip::opening::eliminated(body, opened, -t, cx.stop)?;
        dropped.faces.extend(dropped.strips.keys());
        // A convex round a hair over the wall, its inside round below the smallest round,
        // goes from the cavity's source too: its walls meet sharp there (the pin's
        // `sharpen_inside_rounds`, #33441, `crate::sharpen`).
        dropped
            .faces
            .extend(crate::sharpen::hair_rounds(body, opened, -t, cx)?);
        // An open flat that cuts an open dome off is no wall's end: the cavity is that of the
        // dome run on over it (Brett, D126, `crate::capped`).
        dropped.run_on = crate::capped::run_on(body, opened, cx)?;
        // What the look at the rounds' laws took is off the grant of what is made after it, and told
        // with that, whether anything drops or not.
        return after_reading(dropped.read, cx, |cx| {
            if !dropped.is_empty() {
                return hollow_dropped(
                    body,
                    opened,
                    outer,
                    pair.region,
                    &dropped,
                    thickness,
                    choose,
                    look,
                    cx,
                );
            }
            let past = (looked, tried.without(dropped.read));
            hollow_whole(
                body, open, opened, asks, pair, thickness, join, choose, outer, look, past, cx,
            )
        });
    }
    hollow_whole(
        body,
        open,
        opened,
        asks,
        pair,
        thickness,
        join,
        choose,
        outer,
        look,
        (looked, tried),
        cx,
    )
}

/// [`hollow_past`] where nothing drops from the cavity's source: `asks` are the faces not opened. `looked`
/// and `tried` count from before the look for what drops.
fn hollow_whole(
    body: &Brep,
    open: &[FaceId],
    opened: &BTreeSet<FaceId>,
    asks: Vec<(FaceId, Length)>,
    pair: Pair,
    thickness: Length,
    join: Join,
    choose: Choose,
    outer: Outer<'_>,
    look: &mut Budget,
    (looked, mut tried): (u64, Tried),
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let t = thickness.mm();
    if t < 0.0 && join == Join::Extend {
        // A slot whose moved floor lands on the moved face below it, or passes it, is split off
        // the cavity's source, decided up front from the faces' supports (row `PF5723`,
        // `crate::landing`).
        if let Some(other) = crate::landing::cavity(body, opened, thickness, choose, look, cx)
            .map_err(|e| wall(e, thickness, body))?
        {
            return by_boolean(outer, &other, t, Report::empty(0), cx);
        }
    }
    // Holes that touch are read first: theirs is the feature split, with either join (row `PF12294`).
    let read = crate::features::touching(body, opened, t, look, cx)?;
    // A hole across a round bar that comes out of its side with this wall: the feature split is the
    // shell's route (row `PF14087`, `crate::features`), and bores that meet are split with it. Thin pins
    // come off first, as after an offset's refusal (`crate::thin`).
    // perf: a look at every face for a hollow cylinder, and at its edges for a round side.
    if read.is_none()
        && join == Join::Extend
        && let Some(cross) = crate::features::CrossHoles::of(body, opened, t, look, cx)?
    {
        let pins = shell_without_pins(body, opened, outer, thickness, None, look, cx)?;
        if let Some(done) = pins {
            return Ok(done);
        }
        return tried.next(0, cx, |cx| {
            let other = (cross.cavity(body, opened, thickness, look, cx))
                .map_err(|e| wall(e, thickness, body))?;
            by_boolean(outer, &other, t, Report::empty(0), cx)
        });
    }
    // Bores whose grown interiors are proved to overlap: the feature split is the shell's
    // route, and handles their common material (row `PF7690`, `crate::features`). A body with
    // a pin has a concave foot and is not read here: the pin comes off first, below.
    if read.is_some()
        || (t < 0.0
            && join == Join::Extend
            && crate::features::bores_meet(body, opened, t, look, cx)?)
    {
        return crate::features::shell_by_features(
            body, read, opened, outer, thickness, join, look, cx,
        )?
        .ok_or(OffsetError::Unsupported(
            OffsetUnsupported::TopologyChanges {
                faces: Vec::new(),
                cause: None,
            },
        ));
    }
    // So it is for a pocket with a thread whose turns run into each other (row `PF10713`).
    // A thin pin beside it holds no cavity and is taken off first, as after an offset's refusal
    // (`crate::thin`), which reads what is left for its thread again.
    // perf: every body's faces are read for a thread's two flanks.
    if join == Join::Extend
        && let Some(pocket) = crate::features::banded_pocket(body, opened, thickness, look, cx)?
    {
        let pins = shell_without_pins(body, opened, outer, thickness, Some(&pocket), look, cx)?;
        if let Some(done) = pins {
            return Ok(done);
        }
        return tried.next(0, cx, |cx| {
            let other = (pocket.cavity(body, opened, thickness, look, cx))
                .map_err(|e| wall(e, thickness, body))?;
            by_boolean(outer, &other, t, Report::empty(0), cx)
        });
    }
    // An open face's step along a round run on past an edge whose offsets part: the cavity's
    // source is the body rewired as the offset's topology stands (the pin's open lens,
    // `crate::open_lens`), decided up front in closed form.
    let lensed = if join == Join::Extend {
        crate::open_lens::rewired(body, opened, thickness, look, cx)?
    } else {
        None
    };
    let source = lensed.as_ref().unwrap_or(body);
    // Faces split on one surface are one face of the cavity's source: a sliver the wall
    // consumes goes with its split (the pin's merged offset, row PF3906, `crate::unsplit`), and an
    // edge split where nothing else ends is one edge (row PF13947).
    let unsplit = if t < 0.0 && join == Join::Extend {
        crate::unsplit::unsplit(source, opened, look, cx)?
    } else {
        None
    };
    let source = unsplit.as_ref().unwrap_or(source);
    // A merged pair keeps the lower id: the absorbed face is asked no more.
    let asks: Vec<(FaceId, Length)> = if unsplit.is_some() {
        asks.into_iter()
            .filter(|&(f, _)| source.face(f).is_some())
            .collect()
    } else {
        asks
    };
    // A closed spline wall whose seam an inward wall carries into a grown bore has the
    // cavity's chart moved clear of the bores (the pin's `spline_seams`, row PF3906); the
    // outer skin keeps the body's own chart.
    let recharted = if t < 0.0 && join == Join::Extend {
        crate::spline_seams::clear_crossed_seams(source, open, -t, cx)
    } else {
        None
    };
    let source = recharted.as_ref().unwrap_or(source);
    // Beside an open hollow round the offset would run the wall on over the opening: it ends square there
    // (D195, `crate::smooth_opening`), or the shell is refused, decided from the faces up front.
    if t > 0.0 && join == Join::Extend {
        let over = crate::smooth_opening::slanted(source, thickness, opened, look, cx.stop)?;
        if let Some(faces) = over {
            let mut budget = cx.budget();
            budget.record(look.used().saturating_sub(looked));
            let before = budget.used();
            let Some(other) =
                crate::smooth_opening::grown(source, thickness, opened, &mut budget, cx)?
            else {
                let work = budget.used().saturating_sub(before);
                cx.scratch.note_unreported(work);
                return Err(OffsetError::Unsupported(
                    OffsetUnsupported::TopologyChanges {
                        faces: faces.to_vec(),
                        cause: None,
                    },
                ));
            };
            let made = cx.metered(&mut budget, |cx| {
                by_boolean(outer, &other, t, Report::empty(0), cx)
            });
            if made.is_err() {
                let Done { report, .. } = other;
                cx.scratch.note_unreported(report.work);
            }
            return made;
        }
    }
    let other = match crate::join::offset_faces_opened(source, &asks, opened, join, cx) {
        Ok(gated) => gated,
        // The walls just meet: the cavity is flat, a set of no volume, thinner than the
        // resolution at every point, and the body less it is the body (research 74 §93; the
        // owner's 12-12 ruling: geometry under the resolution is gone). Each face asked open
        // is named: no geometry opens it (row `PF3129`). With no face open the solid region
        // is named (row `PF3289`): the pin refuses it (`NoRoom`, `shell_wall_room` shows no
        // cavity; PF1439), and scx no longer does. The walls overshoot each other by `short`
        // each, so the cavity's width is `-2 short`: gone while that is under the zone, as on
        // every route (row PF6010); walls crossing by the zone or more are refused naming the
        // room ([`wall`]).
        Err(OffsetError::Collapses { short }) if 2.0 * short < body.resolution().zone().mm() => {
            return Ok(cavity_left_out(
                outer.body,
                outer.opened,
                Entity::Region(pair.region),
                NotHonoured::ShellWallsMeet,
            ));
        }
        // The offsets change the topology (a wall sealing below an opening, a cone past
        // its apex): a body that is the intersection of its faces' sides is shelled in one
        // plane (research 74 §94, `CO13`); any other keeps the refusal.
        // A rounded wall's cavity is the body's erosion: a prism's is its section's,
        // whatever the offsets do to the topology (research 74 §95, `CO17`).
        Err(e) if join == Join::Round => {
            let route = if reshapes(&e) || collapses(&e) {
                tried.next_if(cx, |cx| {
                    by_regions(body, opened, outer, t, Route::Erosion, cx)
                })?
            } else {
                None
            };
            let made = match route {
                Some(done) => Ok(done),
                None => tried.next(0, cx, |cx| {
                    by_features(body, opened, outer, thickness, join, e, look, cx)
                }),
            };
            return fell_back(made, cx);
        }
        Err(e) if reshapes(&e) => {
            // Outwards, where every route below declines, a boss grown past the face it stands on is
            // grown apart (`crate::bosses`), on one budget with the offset before.
            if t > 0.0 && join == Join::Extend {
                let mut budget = cx.budget();
                let looked = look.used().saturating_sub(looked);
                let refused = tried.refused(cx);
                budget.record(refused.spent.saturating_add(looked));
                // A wall smooth to an opening ends square there (`crate::smooth_opening`).
                let before = budget.used();
                let square =
                    crate::smooth_opening::grown(source, thickness, opened, &mut budget, cx)?;
                // what it took to decline is told with the next route's shell, or in no report
                let mut aside = 0;
                let grown = if square.is_some() {
                    square
                } else {
                    aside = budget.used().saturating_sub(before);
                    let made = crate::bosses::grown(source, &asks, opened, &e, &mut budget, cx);
                    if !matches!(made, Ok(Some(_))) {
                        cx.scratch.note_unreported(aside);
                    }
                    made?
                };
                if let Some(other) = grown {
                    let nothing = Report::empty(0);
                    let made =
                        cx.metered(&mut budget, |cx| by_boolean(outer, &other, t, nothing, cx));
                    if made.is_err() {
                        let Done { report, .. } = other;
                        cx.scratch
                            .note_unreported(report.work.saturating_add(aside));
                    }
                    match made {
                        // The offset's refusal names the faces; the Boolean's would name nothing asked.
                        Err(e) if e.declines() => {}
                        made => {
                            return fell_back(made.map(|done| refused.told(done, cx)), cx);
                        }
                    }
                }
            }
            // Two bars that cross, whose moved sides part: one hollow, rounded about the edge between
            // them (`crate::parted_bars`), decided from the two cylinders. No way below rounds it.
            if t < 0.0 && join == Join::Extend {
                let bars = tried.next_told(cx, |spent, cx| {
                    let other = crate::parted_bars::hollow(source, opened, &asks, t, spent, cx)
                        .map_err(|e| wall(e, thickness, body))?;
                    (other.map(|other| by_boolean(outer, &other, t, Report::empty(0), cx)))
                        .transpose()
                })?;
                if let Some(done) = bars {
                    return fell_back(Ok(done), cx);
                }
            }
            // An empty cavity is refused (`NoSolid`): the offset's touch is local, and an
            // empty section may as well be walls crossing far past the zone, so neither shows
            // the whole cavity within the zone of gone (zzJN Q1; the band-2 answer is owed
            // where a certificate reads it, `cavity_gone`).
            let sides = Route::Sides {
                empty_refuses: false,
            };
            let regions = tried.next_if(cx, |cx| by_regions(body, opened, outer, t, sides, cx))?;
            let made = match regions {
                Some(done) => Ok(done),
                // A boss the wall reaches through holds no cavity (research 80 `OF9`, `thin`);
                // a body with a concave edge is read as a union of terms of its sides
                // (research 80 `OF15`, `terms`).
                None => {
                    match tried.next_if(cx, |cx| {
                        shell_without_pins(body, opened, outer, thickness, None, look, cx)
                    })? {
                        Some(done) => Ok(done),
                        // A protrusion beyond a shoulder the wall consumes (`consumed`, the pin's
                        // regularized inner source).
                        None => {
                            match tried.next_if(cx, |cx| {
                                shell_without_consumed(body, opened, outer, thickness, cx)
                            })? {
                                Some(done) => Ok(done),
                                None => match tried.next_told(cx, |spent, cx| {
                                    by_terms(body, opened, outer, t, spent, cx)
                                })? {
                                    Some(done) => Ok(done),
                                    // A pocket whose grown walls break through the body's own
                                    // offset (`crate::features`, PF1277).
                                    None => {
                                        match tried.next(0, cx, |cx| {
                                            by_features(
                                                body, opened, outer, thickness, join, e, look, cx,
                                            )
                                        }) {
                                            // Last, so that it changes nothing another route builds:
                                            // bars whose open ends overlap (#905). Only past a refusal
                                            // by name: a stop, a spent budget or a defect is the answer.
                                            Err(e) if e.declines() => {
                                                // On one budget with the attempts before.
                                                let mut budget = cx.budget();
                                                let looked = look.used().saturating_sub(looked);
                                                let refused = tried.refused(cx);
                                                budget.record(refused.spent.saturating_add(looked));
                                                let made = by_more_terms(
                                                    body,
                                                    opened,
                                                    outer,
                                                    t,
                                                    &mut budget,
                                                    cx,
                                                )?;
                                                match made {
                                                    Some(done) => Ok(refused.told(done, cx)),
                                                    // A boss that stands over an edge (row `PF12020`).
                                                    None => over_an_edge(
                                                        body, opened, outer, t, &tried, looked, cx,
                                                    )?
                                                    .ok_or(e),
                                                }
                                            }
                                            made => made,
                                        }
                                    }
                                },
                            }
                        }
                    }
                }
            };
            return fell_back(made, cx);
        }
        // A face's surface collapses (a round turned inside out): a body that is the
        // intersection of its faces' sides, its rounds read by their support lines, drops
        // the face; a cavity that vanishes keeps the wall's refusal (research 74 §95,
        // `CO12b`).
        // A pin the wall collapses holds no cavity: the shell leaves it solid (research 80
        // `OF8`, `thin`).
        Err(e) if collapses(&e) => {
            let sides = Route::Sides {
                empty_refuses: true,
            };
            let regions = tried.next_if(cx, |cx| by_regions(body, opened, outer, t, sides, cx))?;
            let done = match regions {
                Some(done) => Some(done),
                None => {
                    match tried.next_if(cx, |cx| {
                        shell_without_pins(body, opened, outer, thickness, None, look, cx)
                    })? {
                        Some(done) => Some(done),
                        None => {
                            match tried.next_if(cx, |cx| {
                                shell_without_consumed(body, opened, outer, thickness, cx)
                            })? {
                                Some(done) => Some(done),
                                // A pin that stands over an edge has two faces under it (`PF12020`).
                                None if t < 0.0 && join == Join::Extend => {
                                    let looked = look.used().saturating_sub(looked);
                                    over_an_edge(body, opened, outer, t, &tried, looked, cx)?
                                }
                                None => None,
                            }
                        }
                    }
                }
            };
            return fell_back(done.ok_or_else(|| wall(e, thickness, body)), cx);
        }
        // A post twice the wall in radius that stands on a corner of the body has a moved side that only touches
        // the moved walls, and an edge of its foot ends past its start there (`PF12020`).
        Err(e) if t < 0.0 && join == Join::Extend && ends_passed(&e) => {
            let looked = look.used().saturating_sub(looked);
            let done = over_an_edge(body, opened, outer, t, &tried, looked, cx)?;
            return fell_back(done.ok_or_else(|| wall(e, thickness, body)), cx);
        }
        // A screw flank's offset folds, or is not proved clear of a fold (a thread on a post
        // the wall reaches through): with no face open the pin takes its thin features off and
        // shells what is left (`thin_features.rs` `shell_brep`, `refused_for_a_thin_feature`
        // reads `Folds`, #31523, and `NotCertified`, #36335). The pin's own retry: Owed::PinRetry.
        Err(e) if opened.is_empty() && t < 0.0 && screw_may_fold(&e) => {
            return match tried.next_if(cx, |cx| {
                shell_without_pins(body, opened, outer, thickness, None, look, cx)
            })? {
                Some(done) => {
                    cx.scratch.owe(Owed::PinRetry, None);
                    Ok(done)
                }
                None => Err(wall(e, thickness, body)),
            };
        }
        // Walls crossing by the zone or more: refused naming the room, two zones short of the
        // wall at which they meet, read from the supports that move (zzJN Q2). With no face
        // open every face moves by the wall, so the inscribed ball shrinks at unit speed and
        // they meet at `asked - short`; with one open (it stays, slowing the meeting) the
        // convex reach's programme is solved for that wall ([`crate::reach::meets`]). Where
        // neither reads it the refusal is named by the room test (`NoRoom`).
        Err(e @ OffsetError::Collapses { short }) if t < 0.0 => {
            let at = if opened.is_empty() {
                Some(-t - short)
            } else {
                let mut budget = cx.budget();
                crate::reach::meets(source, &asks, -t, &mut budget)
                    .map_err(|_| OffsetError::Exhausted)?
            };
            // The room offered holds a cavity: the reach at that wall reads a solid, both its
            // bounds at or above the zone (zzJX 1); a ball's closed form (`crate::join`'s ball
            // reach, exact by Sterbenz) needs no programme. Otherwise no number is given.
            let held = |room: Length| -> Result<bool, OffsetError> {
                if source
                    .faces()
                    .all(|g| matches!(g.surface(), Surface::Sphere(_)))
                {
                    return Ok(true);
                }
                let scale = room.mm() / -t;
                let at: Vec<(FaceId, Length)> = asks
                    .iter()
                    .map(|&(f, d)| (f, Length::from_mm(d.mm() * scale)))
                    .collect();
                let mut budget = cx.budget();
                Ok(matches!(
                    crate::reach::convex_reach(source, &at, &mut budget)
                        .map_err(|_| OffsetError::Exhausted)?,
                    Some(crate::reach::Reach::Solid { .. })
                ))
            };
            let room = at.map(|at| room(at, body)).filter(|r| r.mm() > 0.0);
            return Err(match room {
                Some(room) if held(room)? => OffsetError::WallTooThin {
                    face: None,
                    room,
                    asked: Length::from_mm(-t),
                    limit: WallLimit::Room,
                },
                _ => e,
            });
        }
        // A body of planes that is no convex solid (an L prism) whose extended offset holds
        // nothing: the offset is the union of its terms' moved sides (`crate::terms`), so the
        // whole cavity is measured, every piece of it, before it is declared gone (zzRG 3, row
        // PF6299; a local wall pair alone cannot decide the shell). Its full signed width is
        // twice the largest inscribed ball's radius: a piece's ball is a solid's witness, but
        // a ball may straddle two pieces at an elbow (zzRN), so it is gone only where every
        // piece is shown to hold no positive ball, or an upper bound covering the elbows is
        // under half the zone (`crate::reach::union_reach`), as on the convex body's route
        // above (PF6010); crossing by the zone or more the shell is refused naming the room,
        // two zones short of the wall at which every piece's walls have met, read from the
        // supports that move. Where neither is read the refusal stands.
        Err(OffsetError::NoSolid) if t < 0.0 && join == Join::Extend => {
            let refused = OffsetError::NoSolid;
            let source_open: BTreeSet<FaceId> = source
                .faces()
                .map(scx_brep::Face::id)
                .filter(|f| !asks.iter().any(|(g, _)| g == f))
                .collect();
            let Some(pieces) = crate::terms::plane_pieces(source, &source_open, t, cx)? else {
                return Err(refused);
            };
            let mut budget = cx.budget();
            let reach = |at: &[(FaceId, Length)], budget: &mut Budget| {
                crate::reach::union_reach(source, &pieces, at, budget)
                    .map_err(|_| OffsetError::Exhausted)
            };
            return match reach(&asks, &mut budget)? {
                Some(crate::reach::Reach::Empty { short })
                    if 2.0 * short < body.resolution().zone().mm() =>
                {
                    Ok(cavity_left_out(
                        outer.body,
                        outer.opened,
                        Entity::Region(pair.region),
                        NotHonoured::ShellWallsMeet,
                    ))
                }
                Some(crate::reach::Reach::Empty { .. }) => {
                    let at = crate::reach::union_meets(source, &pieces, &asks, -t, &mut budget)
                        .map_err(|_| OffsetError::Exhausted)?;
                    // Row PF6302: with a face open, a piece whose walls meet later than
                    // another's (an L's wider leg) leaves at the room a cavity the shell does
                    // not yet build (`Orientation(Inward)`), so no room is offered there until
                    // it does (zzRN).
                    let zone = body.resolution().zone().mm();
                    let at = at
                        .filter(|&(last, first)| source_open.is_empty() || last - first < zone)
                        .map(|(last, _)| last);
                    let Some(room) = at.map(|at| room(at, body)).filter(|r| r.mm() > 0.0) else {
                        return Err(refused);
                    };
                    // The room offered holds a cavity (zzJX 1, as above).
                    let scale = room.mm() / -t;
                    let scaled: Vec<(FaceId, Length)> = asks
                        .iter()
                        .map(|&(f, d)| (f, Length::from_mm(d.mm() * scale)))
                        .collect();
                    match reach(&scaled, &mut budget)? {
                        Some(crate::reach::Reach::Solid { .. }) => Err(OffsetError::WallTooThin {
                            face: None,
                            room,
                            asked: Length::from_mm(-t),
                            limit: WallLimit::Room,
                        }),
                        _ => Err(refused),
                    }
                }
                _ => Err(refused),
            };
        }
        Err(e) => return Err(wall(e, thickness, body)),
    };
    // A cone's apex the wall moves away from its axis is capped by the ball about it (the
    // pin's extended offset's vertex caps, WR-531, `crate::apex`).
    // The body the offset's gate passed whole (row `PF2337`), where capping leaves the
    // offset as it is: a cap's faces are new and its cut splits the cone's.
    let crate::join::Gated {
        done: other,
        passed,
    } = other;
    let passed = if crate::apex::caps(body, &asks, join) {
        None
    } else {
        passed
    };
    let other =
        crate::apex::capped(body, &asks, join, other, cx).map_err(|e| wall(e, thickness, body))?;
    // A rounded wall adds faces the direct writer does not copy: the Boolean takes it.
    if join == Join::Round {
        return by_boolean(outer, &other, t, Report::empty(0), cx);
    }
    // The direct writer edits the body the cavity is made of; pieces of one opening share edges,
    // which it does not take either.
    let rims = match outer.joined {
        None => {
            let whole = if t < 0.0 {
                whole_rims(body, &other.body, opened, look, cx.stop)?
            } else {
                BTreeMap::new()
            };
            direct(body, &other, opened, &whole, t < 0.0, (look, cx.stop))?
        }
        Some(_) => None,
    };
    let Some(rims) = rims else {
        return by_boolean(outer, &other, t, Report::empty(0), cx);
    };
    let mut draft = body.edit();
    let copies = if t < 0.0 {
        inward(&mut draft, body, (&other.body, &other.changes), &rims, pair)?
    } else {
        outward(&mut draft, body, (&other.body, &other.changes), &rims, pair)?
    };
    let mut rings: Vec<FaceId> = Vec::new();
    for (&o, rim) in &rims {
        if let Rim::Whole(cut) = rim {
            let pays = &mut |n: usize| pay(look, n, cx.stop);
            let bodies = (body, &other.body);
            rings.extend(write_rings(
                &mut draft,
                o,
                cut,
                bodies,
                &copies.edges,
                pays,
            )?);
        }
    }
    // A bore from one opening to another leaves its tube on its own: a solid beside the rest.
    if !rings.is_empty() {
        draft.split_lumps_by(
            |n| pay(look, usize::try_from(n).unwrap_or(usize::MAX), cx.stop),
            |e| OffsetError::Defect(OffsetDefect::Table(e)),
        )?;
    }
    let (mut made, changes) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    // The body's faces other than the open ones are the wall's outer faces as they were
    // (`inward` and `outward` turn their sides only), and an inward rim proved a part of its
    // open face crosses none of them; the cavity's copies and the other rims are new.
    let mut unsure = false;
    let mut kept: BTreeSet<FaceId> = BTreeSet::new();
    for f in body.faces().map(scx_brep::Face::id) {
        let stays = match rims.get(&f) {
            None => true,
            // gone, or cut down to rings proved parts of it ([`rings_stand`])
            Some(Rim::Whole(_)) => continue,
            Some(rim) => t < 0.0 && part_of_its_face(body, &made, f, rim),
        };
        if stays {
            kept.insert(f);
        } else {
            unsure = true;
        }
    }
    kept.extend(rings);
    let gated = |made: &Brep| {
        passed.map_or_else(BTreeSet::new, |p| unchanged(made, &other.body, &p, &copies))
    };
    let gate = Tried::new(cx);
    match gate_new(&mut made, &kept, gated, cx) {
        Ok(()) => {
            // A rim's hole that leaves its open face crosses the face's own loop, which the gate
            // does not ask: two loops of one face. Two bars of 80 and 83 whose ends overlap have
            // it: the cavity opens into the longer one's wall past the shorter one's end face, and
            // what stands over it there faces the other way (row `PF11015`). The Boolean is the
            // shell's definition.
            // The walk and that Boolean are on one budget with the offset.
            let mut budget = cx.budget();
            let Report { work: before, .. } = other.report;
            let gate = gate.refused(cx);
            let before = before.saturating_add(gate.spent);
            budget.record(before);
            let leaves = if t < 0.0 && unsure {
                a_hole_leaves((body, &made), &rims, &kept, &mut budget, cx.stop)
            } else {
                Ok(false)
            };
            let walked = budget.used().saturating_sub(before);
            if matches!(leaves, Ok(true)) {
                let walk = Report::empty(walked);
                let made = cx.metered(&mut budget, |cx| by_boolean(outer, &other, t, walk, cx));
                if made.is_err() {
                    cx.scratch.note_unreported(walked);
                }
                let made = made.map(|done| gate.told(done, cx));
                return fell_back(made, cx);
            }
            if let Err(e) = leaves {
                cx.scratch.note_unreported(walked);
                return Err(e);
            }
            // The offset's report stands in the shell's (row `PF3482`), with what the gate and the walk took.
            let mut done = Done::new(made, changes, other.report.kind());
            done.report.extend(Report::empty(walked));
            Ok(gate.told(done, cx))
        }
        // The cavity's wall reaches past an open face (an L-block open at its step): the
        // direct write's faces pass through each other, and the Boolean is the shell's
        // definition (research 74 §94).
        Err(e) if e.changes_topology() => {
            let Report { work: offset, .. } = other.report;
            let made = gate.next(offset, cx, |cx| {
                by_boolean(outer, &other, t, Report::empty(0), cx)
            });
            fell_back(made, cx)
        }
        Err(e) => Err(e),
    }
}

/// How the direct writer makes an open face its rim.
#[derive(Debug, Clone)]
enum Rim {
    /// A plain face (one loop, no seam or pole): it gains the other body's loop as a hole.
    Hole,
    /// A cap on a surface closed in `u`, which the other body's cap on the same surface and
    /// pole lies inside: the rim is the band between their circles ([`Band`]).
    Band(Band),
    /// A flat face whose whole outline runs smoothly into the walls (a foot rounded all round, row
    /// `PF13179`): the cavity's loop on it is the body's own, edge for edge ([`same_places`]), so the
    /// face goes and the cavity's walls end on the body's edges. Taken beside a blend or a spline only
    /// ([`beside_a_net`]); else the Boolean cuts it.
    ///
    /// A loop the cavity moved, as round a hole through the opening (row `PF13391`), leaves a ring of the
    /// face between it and the cavity's: a face of its own for each ([`Ring`]).
    Whole(Vec<Ring>),
}

/// A loop of an open face and the cavity's loop it became, by their places in the two faces' lists: a
/// ring of the face stands between them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Ring {
    own: usize,
    cavity: usize,
}

/// The direct writer's open faces, each with how it becomes its rim.
type Rims = BTreeMap<FaceId, Rim>;

/// Which open faces the direct writer takes, and how; `None` when the shell is the Boolean
/// ([`by_boolean`]); a stop or a spent budget ends it as such. It takes them when no two share an edge, the offset kept the body's faces
/// (or carried its rounds), and each lies on the same surface as its offset's face with both
/// plain (one loop, no seam or pole: [`Rim::Hole`]) and no whole edge of the offset's found along
/// the body's (row `PF7517`), or it is one of `whole` ([`whole_rims`]), or both caps of one seam and pole, the inner inside the outer
/// ([`Rim::Band`], research 74 §94, `CO14b`).
fn direct(
    body: &Brep,
    other: &Done<Offset>,
    opened: &BTreeSet<FaceId>,
    whole: &BTreeMap<FaceId, Vec<Ring>>,
    inward: bool,
    (look, stop): (&mut Budget, &Stop),
) -> Result<Option<Rims>, OffsetError> {
    let ch = &other.changes.faces;
    let kept = |f: FaceId| ch.split_of(f).is_none() && ch.removed.binary_search(&f).is_err();
    // A round the offset carried (taken off, the rest moved, made again: `blends`) is gone
    // from the offset by its id and its new face is copied in like any other.
    let carried = |f: &scx_brep::Face<'_>| {
        ch.split_of(f.id()).is_none()
            && matches!(f.surface(), Surface::Procedural(p)
                if matches!(p.definition(), Definition::Blend(_)))
    };
    // The writer copies the offset in by the body's ids: every face kept or carried (a body
    // of planes offset by winding number is built afresh).
    if !body.faces().all(|f| kept(f.id()) || carried(&f)) {
        return Ok(None);
    }
    let other = &other.body;
    let mut rims = Rims::new();
    for &o in opened {
        let (Some(own), Some(top)) = (body.face(o), other.face(o)) else {
            return Ok(None);
        };
        let long =
            |f: &scx_brep::Face<'_>| f.record().loops.iter().map(|l| l.uses.len()).sum::<usize>();
        pay(look, long(&own) + long(&top), stop)?;
        // With no pole and no seam (an edge the face meets on both sides): the other's loop as a
        // hole would cut the pole off, or cross the seam.
        let seamless = |f: &scx_brep::Face<'_>| {
            f.uses().all(|u| {
                let e = u.edge();
                !matches!(e.shape(), EdgeShape::Collapsed)
                    && e.fins().filter(|x| x.face == f.id()).count() < 2
            })
        };
        let plain = |f: &scx_brep::Face<'_>| f.record().loops.len() == 1 && seamless(f);
        let alone = own.uses().all(|u| {
            !u.edge()
                .fins()
                .any(|f| f.face != o && opened.contains(&f.face))
        });
        if own.surface() != top.surface() || !alone {
            return Ok(None);
        }
        let rings = (whole.get(&o)).filter(|_| seamless(&own) && seamless(&top));
        let rim = if let Some(rings) = rings {
            Rim::Whole(rings.clone())
        } else if plain(&own) && plain(&top) {
            // Where the cavity's face has a whole edge along the open face's own (a wall ends
            // square there, or the whole face opens), the two loops meet along it and one is no
            // hole of the other: the Boolean cuts it. Found on lines by place, on other curves by
            // record, and only for the cavity's whole edge: one that runs past the face's, or an
            // arc written on another frame, is not, so finding none is no proof that the loops
            // are apart. Two caps are told apart by [`band`]; the seam they share bounds neither.
            //
            // Outward it is the open face's edge that lies whole along the grown one's, which runs on
            // to the walls round the ends (#3424): both loops held that line, and the check found the
            // rim's edges on each other.
            let edges: Vec<EdgeId> = own.uses().map(|u| u.edge().id()).collect();
            let round: Vec<EdgeId> = top.uses().map(|u| u.edge().id()).collect();
            let (own, top) = (
                (body, edges.iter().copied()),
                (other, round.iter().copied()),
            );
            let tol = body.resolution().zone().mm();
            if any_runs_on(top.clone(), own.clone(), tol, look, stop)?
                || !inward && any_runs_on(own, top, tol, look, stop)?
            {
                return Ok(None);
            }
            Rim::Hole
        } else {
            // The band is the outer cap less the inner: the body's face less the cavity's
            // inward, the grown face less the body's outward.
            let (outer, inner) = if inward {
                ((body, o), (other, o))
            } else {
                ((other, o), (body, o))
            };
            let Some(band) = band(outer, inner) else {
                return Ok(None);
            };
            Rim::Band(band)
        };
        rims.insert(o, rim);
    }
    Ok(Some(rims))
}

/// How many stored values at most are read to see whether the edge `x` is on a curve the same as `curve`, over the look at the pair
/// itself: none unless both are nets with as many knots, else each knot, pole and, of a rational one, weight and weighted pole.
fn same_reads(curve: &Curve, x: &EdgeShape) -> usize {
    let (Curve::Nurbs(a), EdgeShape::Curve { curve, .. }) = (curve, x) else {
        return 0;
    };
    let Curve::Nurbs(b) = curve else {
        return 0;
    };
    let (knots, poles) = (a.knots().len(), a.points().len());
    if knots != b.knots().len() {
        return 0;
    }
    knots + poles * if a.is_rational() { 3 } else { 1 }
}

/// Pays for what [`shared`] reads of the edge `e` and each of `by` stored apart, over the look at each pair: nothing where `e`
/// is no net.
fn pay_same_reads(
    e: &EdgeShape,
    by: &[&EdgeShape],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetError> {
    let EdgeShape::Curve {
        curve: curve @ Curve::Nurbs(_),
        ..
    } = e
    else {
        return Ok(());
    };
    for x in by {
        let reads = same_reads(curve, x);
        if reads > 0 {
            pay(budget, reads, stop)?;
        }
    }
    Ok(())
}

/// Whether one of the edges `of` lies whole along the edges `by` ([`runs_on`]), each list on its body. All pairs are compared,
/// [`BLOCK`] of them paid for and made between two looks at the stop.
fn any_runs_on(
    (a, of): (&Brep, impl Iterator<Item = EdgeId>),
    (b, by): (&Brep, impl ExactSizeIterator<Item = EdgeId> + Clone),
    tol: f64,
    look: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    const BLOCK: usize = 64;
    for e in of.filter_map(|e| a.edge(e)) {
        let (mut stretches, mut slack) = (Vec::new(), 0.0);
        let mut rest = by.clone();
        while rest.len() > 0 {
            pay(look, rest.len().min(BLOCK), stop)?;
            let some: Vec<_> = (rest.by_ref().take(BLOCK))
                .filter_map(|x| b.edge(x))
                .collect();
            let shapes = some.iter().map(|x| x.shape());
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                let mut shapes = shapes;
                if shapes.any(|x| matches!(x, EdgeShape::Collapsed)) {
                    return Ok(true);
                }
                continue;
            };
            // a net is read against one other at a time, each paid for by its length
            let step = if matches!(curve, Curve::Nurbs(_)) {
                1
            } else {
                BLOCK
            };
            for part in some.chunks(step) {
                let reads = part.iter().map(|x| same_reads(curve, x.shape())).sum();
                if reads > 0 {
                    pay(look, reads, stop)?;
                }
                let found = shared(curve, *interval, part.iter().map(|x| x.shape()), tol);
                stretches.extend(found.0);
                slack = found.1;
            }
        }
        stretches.sort_by(|a: &[f64; 2], b| a[0].total_cmp(&b[0]));
        if let EdgeShape::Curve { interval, .. } = e.shape()
            && covered(&stretches, slack, *interval)
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The faces of `opened` that go whole ([`Rim::Whole`]) where `cavity` is taken out of `body`, each with
/// the rings it leaves: a loop beside a blend or a spline goes, and every other loop goes too or leaves a
/// ring that is proved one ([`rings_stand`]). Beside such a face another opening of several loops, which
/// would send the shell to the Boolean, is cut down to its rings as well.
///
/// What is read is paid for first: the uses of both faces' loops, the fins and curves of their edges, and
/// for a ring what its proof reads.
fn whole_rims(
    body: &Brep,
    cavity: &Brep,
    opened: &BTreeSet<FaceId>,
    look: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, Vec<Ring>>, OffsetError> {
    let mut whole = BTreeMap::new();
    let mut others = Vec::new();
    for &o in opened {
        pay(look, 1, stop)?;
        let (Some(own), Some(top)) = (body.face(o), cavity.face(o)) else {
            continue;
        };
        let (own, top) = (own.record(), top.record());
        if own.loops.len() != top.loops.len() {
            continue;
        }
        // the uses of both, which the look for what is left ([`rings_left`]) goes over too
        for l in own.loops.iter().chain(&top.loops) {
            pay(look, l.uses.len(), stop)?;
        }
        let mut net = false;
        for l in &own.loops {
            net = net || beside_a_net(body, o, l, look, stop)?;
        }
        if !net {
            if own.loops.len() > 1 {
                others.push(o);
            }
            continue;
        }
        match rings_left((body, own), (cavity, top), look, stop)? {
            Some(rings) if rings.len() < own.loops.len() => {
                whole.insert(o, rings);
            }
            _ => {}
        }
    }
    if whole.is_empty() {
        return Ok(whole);
    }
    for o in others {
        let (Some(own), Some(top)) = (body.face(o), cavity.face(o)) else {
            continue;
        };
        if let Some(rings) = rings_left((body, own.record()), (cavity, top.record()), look, stop)? {
            whole.insert(o, rings);
        }
    }
    Ok(whole)
}

/// The rings that are left of the open face `own` of `body` where the cavity's face `top` is taken from
/// it, a loop the cavity left as it was leaving none ([`same_places`]). `None` where a loop of one is not
/// found again in the other, or a ring is not proved one ([`rings_stand`]). The uses of both are paid for
/// by the caller.
fn rings_left(
    (body, own): (&Brep, &FaceRecord),
    (cavity, top): (&Brep, &FaceRecord),
    look: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Ring>>, OffsetError> {
    let mut at: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (k, l) in top.loops.iter().enumerate() {
        at.extend(l.uses.iter().map(|u| (u.edge, k)));
    }
    let mut rings = Vec::new();
    for (i, a) in own.loops.iter().enumerate() {
        let k = a.uses.first().and_then(|u| at.get(&u.edge)).copied();
        let Some((k, b)) = k.and_then(|k| Some((k, top.loops.get(k)?))) else {
            return Ok(None);
        };
        if !same_edges(a, b) {
            return Ok(None);
        }
        if !same_places((body, a), cavity, look, stop)? {
            rings.push(Ring { own: i, cavity: k });
        }
    }
    Ok(rings_stand(own, top, &rings, look, stop)?.then_some(rings))
}

/// Whether what `top` leaves of `own` is the `rings`, one face each, proved in uv: the cavity's loop of
/// each ring lies inside `own`; of that loop and the face's own one goes round the other; and no two
/// rings' cavity loops meet or lie in each other's rings. Every other loop is one the two faces share, and
/// lies in no ring nor in the hole of one. So the cavity's face is a part of `own` and nothing else is left.
///
/// Every step is paid for first. `false` is no proof of the contrary; nor is anything proved on a chart
/// that repeats.
fn rings_stand(
    own: &FaceRecord,
    top: &FaceRecord,
    rings: &[Ring],
    look: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let domain = own.surface.domain();
    let repeats = |d| matches!(d, ParamDomain::Periodic { .. });
    if rings.is_empty() {
        return Ok(true);
    }
    if repeats(domain.u) || repeats(domain.v) {
        return Ok(false);
    }
    let pays = &mut |n: u64| pay(look, usize::try_from(n).unwrap_or(usize::MAX), stop);
    let region = |loops: Vec<LoopRecord>, pays: &mut dyn FnMut(u64) -> Result<(), OffsetError>| {
        LoopsRegion::read_by(own.surface.clone(), loops, pays)
    };
    for l in &own.loops {
        pays(1 + l.uses.len() as u64)?;
    }
    let face = region(own.loops.clone(), pays)?;
    let mut face = face.cell_sides();
    // each ring's loops, as the ring runs along them: the face's own and the cavity's turned round
    let mut loops = Vec::with_capacity(rings.len());
    for r in rings {
        let (Some(a), Some(b)) = (own.loops.get(r.own), top.loops.get(r.cavity)) else {
            return Ok(false);
        };
        pays((a.uses.len() + b.uses.len()) as u64)?;
        loops.push([
            region(vec![a.clone()], pays)?,
            region(vec![reversed(b)], pays)?,
        ]);
    }
    let start = |f: &LoopsRegion| Some(uv_ends(f.loops().first()?.uses.first()?).0);
    let mut sides = Vec::with_capacity(loops.len());
    for [a, b] in &loops {
        let (Some(from), Some(to)) = (start(a), start(b)) else {
            return Ok(false);
        };
        let (Some(reach_a), Some(reach_b)) = (reach(a, pays)?, reach(b, pays)?) else {
            return Ok(false);
        };
        if !all_on(b, &mut face, UvSide::Inside, pays)? {
            return Ok(false);
        }
        let (mut of_a, mut of_b) = (a.cell_sides(), b.cell_sides());
        if of_a.side_of_point_by(to, &mut *pays)? != Some(UvSide::Inside)
            || of_b.side_of_point_by(from, &mut *pays)? != Some(UvSide::Inside)
        {
            return Ok(false);
        }
        sides.push((reach_a.union(reach_b), b, to, of_b));
    }
    // Rings whose boxes are apart are apart: each box holds the ring and the hole in it.
    sides.sort_by(|x, y| x.0.min().x.total_cmp(&y.0.min().x));
    for i in 0..sides.len() {
        let (before, after) = sides.split_at_mut(i + 1);
        let Some((box_a, _, from, of_a)) = before.last_mut() else {
            continue;
        };
        for (box_b, b, to, of_b) in after {
            pays(1)?;
            if box_b.min().x > box_a.max().x {
                break;
            }
            if box_b.min().y > box_a.max().y || box_a.min().y > box_b.max().y {
                continue;
            }
            if of_a.side_of_point_by(*to, &mut *pays)? != Some(UvSide::Outside)
                || of_b.side_of_point_by(*from, &mut *pays)? != Some(UvSide::Outside)
                || !all_on(b, of_a, UvSide::Outside, pays)?
            {
                return Ok(false);
            }
        }
    }
    // A loop that leaves no ring lies in none, nor in the hole of one.
    let ringed: BTreeSet<usize> = rings.iter().map(|r| r.own).collect();
    let others = (own.loops.iter().enumerate()).filter(|(i, _)| !ringed.contains(i));
    for (_, l) in others {
        pays(1)?;
        let Some(at) = l.uses.first().map(|u| uv_ends(u).0) else {
            return Ok(false);
        };
        for (_, _, _, of_ring) in &mut sides {
            if of_ring.side_of_point_by(at, &mut *pays)? != Some(UvSide::Outside) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// A uv box round every loop of `f`, each pcurve's enclosure paid for before it is read.
fn reach(
    f: &LoopsRegion,
    pays: &mut impl FnMut(u64) -> Result<(), OffsetError>,
) -> Result<Option<Extent2d>, OffsetError> {
    let mut all: Option<Extent2d> = None;
    for u in f.loops().iter().flat_map(|l| &l.uses) {
        pays(reading(&u.geom) as u64)?;
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            return Ok(None);
        };
        let q = curve.enclose_over(interval.min(), interval.max());
        let Some(one) = Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi) else {
            return Ok(None);
        };
        all = Some(all.map_or(one, |a| a.union(one)));
    }
    Ok(all)
}

/// Whether every loop of `f` is proved on the side `want` of the region of `sides`, piece by piece, each
/// pcurve halved at most [`HOLE_HALVINGS`] times. Each piece is paid for before it is read.
fn all_on(
    f: &LoopsRegion,
    sides: &mut CellSides<'_>,
    want: UvSide,
    pays: &mut impl FnMut(u64) -> Result<(), OffsetError>,
) -> Result<bool, OffsetError> {
    for u in f.loops().iter().flat_map(|l| &l.uses) {
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            return Ok(false);
        };
        let mut left = vec![(interval.min(), interval.max(), 0)];
        while let Some((a, b, halved)) = left.pop() {
            pays(reading(&u.geom) as u64)?;
            let q = curve.enclose_over(a, b);
            let Some(cell) = Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi) else {
                return Ok(false);
            };
            match sides.side_of_by(cell, &mut *pays)? {
                Some(side) if side == want => {}
                Some(UvSide::Near) if halved < HOLE_HALVINGS => {
                    let m = f64::midpoint(a, b);
                    left.extend([(a, m, halved + 1), (m, b, halved + 1)]);
                }
                _ => return Ok(false),
            }
        }
    }
    Ok(true)
}

/// Whether a face across one of the edges of `own`, a loop of the open face `o`, is a blend or a
/// spline. The Boolean traces such a face against the cavity's, which with exact proofs takes a
/// minute and more on leaning sides. Between planes, cylinders and tori it has closed forms, and is
/// quicker than asking the written rim's faces whether they cross: 0.10 s against 0.15 s on a box of
/// 60 x 40 x 20.
///
/// The faces are read off the edges' fins. The fins' uses are not asked for: finding one on a face
/// of many uses builds a table over all the body's faces.
fn beside_a_net(
    body: &Brep,
    o: FaceId,
    own: &LoopRecord,
    look: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    for e in own.uses.iter().filter_map(|u| body.edge(u.edge)) {
        pay(look, e.fins().len(), stop)?;
        let net = |f: FaceId| {
            body.face(f)
                .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_)))
        };
        if e.fins().any(|x| x.face != o && net(x.face)) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the loops `a` and `b` run along edges of the same ids in the same order and sense.
fn same_edges(a: &LoopRecord, b: &LoopRecord) -> bool {
    let from = (a.uses.first()).and_then(|f| b.uses.iter().position(|u| u.edge == f.edge));
    from.is_some_and(|from| {
        let mut run = a.uses.iter().zip(b.uses.iter().cycle().skip(from));
        a.uses.len() == b.uses.len() && run.all(|(x, y)| x.edge == y.edge && x.sense == y.sense)
    })
}

/// Whether the cavity left every edge of `a`, a loop of an open face of `body`, as it was: with the
/// body's curve, stretch, ends and places, to the bit. Nothing is measured.
fn same_places(
    (body, a): (&Brep, &LoopRecord),
    cavity: &Brep,
    look: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let place = |b: &Brep, v: VertexId| b.vertex(v).map(scx_brep::Vertex::point);
    for u in &a.uses {
        let (Some(x), Some(y)) = (body.edge(u.edge), cavity.edge(u.edge)) else {
            return Ok(false);
        };
        if let EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } = x.shape()
        {
            pay(look, n.points().len(), stop)?;
        }
        if x.geometry() != y.geometry()
            || x.ends() != y.ends()
            || x.ends().iter().any(|&v| place(body, v) != place(cavity, v))
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// How many times a hole's pcurve is halved in [`part_of_its_face`] before its place is left
/// unproved (a choice of method: a rim left unproved is asked).
const HOLE_HALVINGS: u32 = 8;

/// Whether the rim an inward shell makes of the open face `o` is proved a part of `o` as
/// `body` has it, so that it passes through no face of `body` that `o` does not (row
/// `PF7708`). The gate takes a body's own faces as known not to pass through each other
/// ([`gate_new`]), so such a rim is not asked against them. One not proved so is.
///
/// - [`Rim::Hole`]: the surface and the first loop are read back as `body`'s own, the loop's
///   edges and corners with their records unchanged, and every other loop is proved inside
///   `o` in uv, piece by piece ([`scx_brep::Face::side_of_cell`]). A hole that leaves the face
///   (a cavity that reaches past it) is not proved so.
/// - [`Rim::Band`]: [`band`] found the inner circle strictly between the outer circle and the
///   pole on one seam, and [`write_band`] leaves the outer circle, the one edge a cap shares
///   with another face, as it was.
///
/// An outward shell's rim lies outside its open face: this does not hold of it.
fn part_of_its_face(body: &Brep, made: &Brep, o: FaceId, rim: &Rim) -> bool {
    if matches!(rim, Rim::Band(_)) {
        return true;
    }
    let (Some(own), Some(new)) = (body.face(o), made.face(o)) else {
        return false;
    };
    let ([outer], [first, holes @ ..]) =
        (own.record().loops.as_slice(), new.record().loops.as_slice())
    else {
        return false;
    };
    let corner = |v: VertexId| match (body.vertex(v), made.vertex(v)) {
        (Some(a), Some(b)) => a.record() == b.record(),
        _ => false,
    };
    let edge = |e: EdgeId| match (body.edge(e), made.edge(e)) {
        (Some(a), Some(b)) => a.geometry() == b.geometry() && a.ends().into_iter().all(corner),
        _ => false,
    };
    if !same_surface(own.surface(), new.surface())
        || outer != first
        || !outer.uses.iter().all(|u| edge(u.edge))
    {
        return false;
    }
    let mut sides = own.cell_sides();
    holes.iter().flat_map(|l| &l.uses).all(|u| {
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            return false;
        };
        let mut left = vec![(interval.min(), interval.max(), 0)];
        while let Some((a, b, halved)) = left.pop() {
            let q = curve.enclose_over(a, b);
            let cell = Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi);
            match cell.and_then(|c| sides.side_of(c)) {
                Some(UvSide::Inside) => {}
                Some(UvSide::Near) if halved < HOLE_HALVINGS => {
                    let m = f64::midpoint(a, b);
                    left.extend([(a, m, halved + 1), (m, b, halved + 1)]);
                }
                _ => return false,
            }
        }
        true
    })
}

/// Whether a hole of one of the `rims` not in `kept` leaves its face ([`hole_leaves_its_face`]): read
/// up to the first that does.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`].
fn a_hole_leaves(
    bodies: (&Brep, &Brep),
    rims: &BTreeMap<FaceId, Rim>,
    kept: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    for (&f, rim) in rims {
        crate::terms::pay(budget, stop, 1)?;
        if !kept.contains(&f) && hole_leaves_its_face(bodies, f, rim, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// What one reading of a pcurve over its range costs.
fn reading(g: &UseGeom) -> usize {
    match g {
        UseGeom::Pcurve { curve, interval } => match curve {
            Curve2::Nurbs(net) => net.points().len(),
            Curve2::OnChart(c) => 1 + c.spans_over(interval.min(), interval.max()),
            _ => 1,
        },
        UseGeom::Point(_) => 1,
    }
}

/// Whether a hole the direct writer cut in the open face `o` of `body` is proved to leave it: a
/// point of it lies outside the face, with all of the uv round it to the resolution's number. In a
/// plane's uv, which is in millimetres, that is the resolution itself; in another chart it is no
/// length, only a margin past the rounding, and that the point is outside is still proved.
/// `false` is no proof that the hole stays inside, as where the two loops only touch.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`].
// perf: asked of a rim not proved a part of its face alone; at most 2^HOLE_HALVINGS pieces of an edge.
fn hole_leaves_its_face(
    (body, made): (&Brep, &Brep),
    o: FaceId,
    rim: &Rim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let (Rim::Hole, Some(own), Some(new)) = (rim, body.face(o), made.face(o)) else {
        return Ok(false);
    };
    let mut boundary = 0_usize;
    for l in &own.record().loops {
        crate::terms::pay(budget, stop, 1)?;
        for u in &l.uses {
            crate::terms::pay(budget, stop, 1)?;
            boundary = boundary.saturating_add(reading(&u.geom));
        }
    }
    // the boundary's enclosures, worked out at the first question
    crate::terms::pay(budget, stop, boundary)?;
    let mut sides = own.cell_sides();
    let zone = body.resolution().zone().mm();
    let holes = new.record().loops.iter().skip(1);
    for u in holes.flat_map(|l| &l.uses) {
        crate::terms::pay(budget, stop, 1)?;
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            continue;
        };
        // three cells a piece, each enclosed on the hole's edge and held against the face's loops
        let each = boundary.saturating_add(reading(&u.geom)).saturating_mul(3);
        let mut left = vec![(interval.min(), interval.max(), 0)];
        while let Some((a, b, halved)) = left.pop() {
            crate::terms::pay(budget, stop, each)?;
            // a corner that sticks out is the farthest point there is
            let out = [a, b].iter().any(|&w| {
                let p = curve.enclose_over(w, w);
                let about = Extent2d::from_bounds(
                    (p.x.lo - zone).next_down(),
                    (p.y.lo - zone).next_down(),
                    (p.x.hi + zone).next_up(),
                    (p.y.hi + zone).next_up(),
                );
                about.and_then(|c| sides.side_of(c)) == Some(UvSide::Outside)
            });
            if out {
                return Ok(true);
            }
            let q = curve.enclose_over(a, b);
            let cell = Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi);
            let side = cell.and_then(|c| sides.side_of(c));
            if side != Some(UvSide::Inside) && halved < HOLE_HALVINGS {
                let m = f64::midpoint(a, b);
                left.extend([(a, m, halved + 1), (m, b, halved + 1)]);
            }
        }
    }
    Ok(false)
}

/// A cap on a surface closed in `u`: a face of one loop of four uses, its seam twice (once
/// each way, at the two ends of `u`'s period), a pole, and a circle (a closed edge, straight
/// in uv at one `v`) running once round. In uv it is a rectangle, one side the pole.
#[derive(Debug, Clone, Copy)]
struct Cap {
    /// The positions in the loop of the pole's and the circle's uses.
    pole: usize,
    circle: usize,
    /// The seam.
    seam: EdgeId,
    /// The `v` of the pole and of the circle.
    pole_v: f64,
    circle_v: f64,
}

/// A use's ends in uv, in the loop's direction.
fn uv_ends(u: &EdgeUse) -> (Point2, Point2) {
    match &u.geom {
        UseGeom::Point(q) => (*q, *q),
        UseGeom::Pcurve { curve, interval } => {
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            if u.sense == Sense::Forward {
                (a, b)
            } else {
                (b, a)
            }
        }
    }
}

/// Whether two uv numbers are the same, to a relative `1e-12`.
fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-12 * (1.0 + a.abs().max(b.abs()))
}

/// Whether a use's image is straight in uv along one `v` (`along_v` false: its `v` is fixed)
/// or one `u` (`along_v` true: its `u` is fixed).
fn straight(u: &EdgeUse, along_v: bool) -> bool {
    let line = match &u.geom {
        UseGeom::Point(_) => true,
        UseGeom::Pcurve { curve, .. } => {
            matches!(curve, Curve2::Line(_) | Curve2::AngleLine(_))
        }
    };
    let (a, b) = uv_ends(u);
    line && if along_v {
        same(a.x, b.x)
    } else {
        same(a.y, b.y)
    }
}

/// `face` of `body` read as a [`Cap`], when it is one.
fn cap(body: &Brep, face: FaceId) -> Option<Cap> {
    let f = body.face(face)?;
    let [l] = f.record().loops.as_slice() else {
        return None;
    };
    let [u0, u1, u2, u3] = l.uses.as_slice() else {
        return None;
    };
    let uses = [u0, u1, u2, u3];
    let at = |k: usize| uses.get(k % 4).copied();
    let s = (0..2).find(|&i| {
        at(i)
            .zip(at(i + 2))
            .is_some_and(|(a, b)| a.edge == b.edge && a.sense != b.sense)
    })?;
    let (ends_a, ends_b) = ((s + 1) % 4, (s + 3) % 4);
    let kind = |k: usize| {
        at(k)
            .and_then(|u| body.edge(u.edge))
            .map(scx_brep::Edge::shape)
    };
    let (pole, circle) = match (kind(ends_a)?, kind(ends_b)?) {
        (EdgeShape::Collapsed, EdgeShape::Curve { .. }) => (ends_a, ends_b),
        (EdgeShape::Curve { .. }, EdgeShape::Collapsed) => (ends_b, ends_a),
        _ => return None,
    };
    let (seam_use, other_use, pole_use, circle_use) = (at(s)?, at(s + 2)?, at(pole)?, at(circle)?);
    let seam = body.edge(seam_use.edge)?;
    let circle_edge = body.edge(circle_use.edge)?;
    let [c0, c1] = circle_edge.ends();
    // The seam is met only by this face, twice; the pole only once; the circle is closed.
    let only =
        |e: scx_brep::Edge<'_>, n: usize| e.fins().len() == n && e.fins().all(|x| x.face == face);
    if !only(seam, 2) || !only(body.edge(pole_use.edge)?, 1) || c0 != c1 {
        return None;
    }
    // A rectangle in uv: the seam's uses along one `u` each, the pole and circle along one
    // `v`, each use ending where the next starts.
    let closed = uses
        .iter()
        .zip(uses.iter().cycle().skip(1))
        .all(|(this, next)| {
            let (_, end) = uv_ends(this);
            let (start, _) = uv_ends(next);
            same(end.x, start.x) && same(end.y, start.y)
        });
    let sides = straight(seam_use, true)
        && straight(other_use, true)
        && straight(pole_use, false)
        && straight(circle_use, false);
    let (s_u, other_u) = (uv_ends(seam_use).0.x, uv_ends(other_use).0.x);
    if !closed || !sides || same(s_u, other_u) {
        return None;
    }
    Some(Cap {
        pole,
        circle,
        seam: seam.id(),
        pole_v: uv_ends(pole_use).0.y,
        circle_v: uv_ends(circle_use).0.y,
    })
}

/// The band an outer cap less an inner one leaves, on one surface: the outer's loop with its
/// pole's use replaced by the inner's circle run backwards, and the seam's uses narrowed to
/// run between the two circles.
#[derive(Debug, Clone)]
struct Band {
    /// The outer and inner caps.
    outer: Cap,
    inner: Cap,
    /// The narrowed seam: the outer seam's curve over this interval.
    interval: Extent1d,
    /// Whether the inner circle's vertex is at the interval's start (else the outer's is).
    inner_first: bool,
}

/// The band of `outer` less `inner` (each a body and face on one surface, checked by the
/// caller), when both are caps of the same seam and pole and the inner circle lies strictly
/// between the outer circle and the pole: on the outer seam's curve, within the resolution.
fn band(outer: (&Brep, FaceId), inner: (&Brep, FaceId)) -> Option<Band> {
    let (a, b) = (cap(outer.0, outer.1)?, cap(inner.0, inner.1)?);
    let (lo, hi) = if a.circle_v < a.pole_v {
        (a.circle_v, a.pole_v)
    } else {
        (a.pole_v, a.circle_v)
    };
    if !same(a.pole_v, b.pole_v)
        || b.circle_v <= lo
        || b.circle_v >= hi
        || same(b.circle_v, a.circle_v)
    {
        return None;
    }
    let seam = outer.0.edge(a.seam)?;
    let EdgeShape::Curve { curve, interval } = seam.shape() else {
        return None;
    };
    let face = outer.0.face(outer.1)?;
    let circle_use = face.record().loops.first()?.uses.get(a.circle)?;
    let pole_use = face.record().loops.first()?.uses.get(a.pole)?;
    let circle_vertex = outer.0.edge(circle_use.edge)?.ends()[0];
    let pole_vertex = outer.0.edge(pole_use.edge)?.ends()[0];
    // The outer seam runs from its circle's vertex to its pole.
    let [s0, s1] = seam.ends();
    let circle_at_start = match (
        s0 == circle_vertex,
        s1 == pole_vertex,
        s0 == pole_vertex,
        s1 == circle_vertex,
    ) {
        (true, true, _, _) => true,
        (_, _, true, true) => false,
        _ => return None,
    };
    let b_face = inner.0.face(inner.1)?;
    let b_circle = b_face.record().loops.first()?.uses.get(b.circle)?;
    let b_vertex = inner.0.vertex(inner.0.edge(b_circle.edge)?.ends()[0])?;
    let b_pole = inner
        .0
        .edge(b_face.record().loops.first()?.uses.get(b.pole)?.edge)?;
    let zone = outer.0.resolution().zone();
    let pole_point = outer.0.vertex(pole_vertex)?.point();
    if (inner.0.vertex(b_pole.ends()[0])?.point() - pole_point).length() > zone.mm() {
        return None;
    }
    let scx_curve::Inversion::Inside(foot) = curve.invert(b_vertex.point(), Some(interval)).ok()?
    else {
        return None;
    };
    if !foot.is_on(zone) || foot.at <= interval.min() || foot.at >= interval.max() {
        return None;
    }
    let (start, end) = if circle_at_start {
        (interval.min(), foot.at)
    } else {
        (foot.at, interval.max())
    };
    Some(Band {
        outer: a,
        inner: b,
        interval: Extent1d::new(start, end)?,
        inner_first: !circle_at_start,
    })
}

/// The shell as a Boolean of the body and its offset (`other`): the body less the cavity
/// inward, the grown body less the body outward. Each open face the offset kept lies on its
/// offset's face (left where it is), stated to the Boolean as a fact.
pub(crate) fn by_boolean(
    outer: Outer<'_>,
    other: &Done<Offset>,
    t: f64,
    before: Report<Shelled>,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    // A piece of a joined face may lie clear of the opening: nothing is stated of it.
    let (whole, read) = match outer.joined {
        Some(joined) => cx.own_budget(|budget, cx| {
            let work = &mut crate::thread_bands::Work {
                budget,
                stop: cx.stop,
            };
            let whole = left_whole(outer.opened, &joined.faces, work)
                .map_err(crate::thread_bands::halted)?;
            Ok::<_, OffsetError>((Some(whole), budget.used()))
        })?,
        None => (None, 0),
    };
    // The openings the offset joined into a wall of its own a hair from them: only a join is noted on
    // the offset's body, so any other is not looked for.
    let mut landed = Vec::new();
    let mut read = read;
    if !other.body.removed().is_empty() {
        let (into, work) = joined_into(outer.body, (outer.opened, whole.as_ref()), other, cx)
            .inspect_err(|_| cx.scratch.note_unreported(read))?;
        landed = into;
        read += work;
    }
    let mut done = cut_by(outer, other, t, (whole.as_ref(), &landed), before, cx)
        .inspect_err(|_| cx.scratch.note_unreported(read))?;
    done.report.extend(Report::empty(read));
    Ok(done)
}

/// The faces of `opened` that stay themselves through the changes `joined` and that no other of them goes
/// into. A unit for each record of the changes, each opening and each face one became.
fn left_whole(
    opened: &BTreeSet<FaceId>,
    joined: &EntityChanges<FaceId>,
    work: &mut crate::thread_bands::Work<'_>,
) -> Result<BTreeSet<FaceId>, scx_surface::one_to_one::Halted> {
    let kept = joined.kept_index(|n| work.pay(n as u64))?;
    // each face the openings became, with the one opening it is of, if it is of one
    let mut of: BTreeMap<FaceId, Option<FaceId>> = BTreeMap::new();
    for &face in opened {
        work.pay(1)?;
        for left in kept.of(face) {
            work.pay(1)?;
            of.entry(left)
                .and_modify(|one| *one = None)
                .or_insert(Some(face));
        }
    }
    Ok(of
        .into_iter()
        .filter_map(|(left, one)| (one == Some(left)).then_some(left))
        .collect())
}

/// The phase in which the body and its offset are taken from each other: with leaning walls and exact
/// proofs by far the longest.
const CUT: &str = "shell: the cut";

/// [`by_boolean`], with the openings the join left `whole` where there was one, and those the offset joined into
/// a wall of its own, each with that wall (`landed`, [`joined_into`]).
fn cut_by(
    outer: Outer<'_>,
    other: &Done<Offset>,
    t: f64,
    (whole, landed): (Option<&BTreeSet<FaceId>>, &[(FaceId, FaceId)]),
    before: Report<Shelled>,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let other_report = other.report.clone().kind();
    let Outer {
        body,
        opened,
        joined,
    } = outer;
    // The offset's changes run from the body the cavity is made of; after the join's they run from
    // `body`, so every origin read below names an entity of the input.
    let composed = joined.map(|j| j.clone().then(other.changes.clone(), &other.body, |o| o));
    let other_changes = composed.as_ref().unwrap_or(&other.changes);
    let ch = &other.changes.faces;
    let facts: Incidences = opened
        .iter()
        .filter(|&&o| {
            whole.is_none_or(|w| w.contains(&o))
                && other.body.face(o).is_some()
                && ch.split_of(o).is_none()
                && ch.removed.binary_search(&o).is_err()
        })
        .map(|&o| Fact::FaceOnFace { a: o, b: o })
        .chain(landed.iter().map(|&(mine, its)| {
            let (a, b) = if t < 0.0 { (mine, its) } else { (its, mine) };
            Fact::FaceOnFace { a, b }
        }))
        .collect();
    let other = &other.body;
    let (a, b) = if t < 0.0 {
        (body, other)
    } else {
        (other, body)
    };
    cx.trace.event(Event::Phase(CUT));
    let done =
        boolean_given(a, b, BooleanOp::Subtract, &facts, cx).map_err(OffsetError::Boolean)?;
    if lost_cavity(body, &done.body, opened, t) {
        return Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
            ShellWhy::NoCavity,
        )));
    }
    let looked = cx.own_budget(|look, cx| {
        no_new_contact(body, &done, t < 0.0, look, cx.stop).map_err(|e| match joined {
            None if t > 0.0 => hollow_touches(body, &done, e, look, cx.stop),
            _ => e,
        })?;
        Ok::<_, OffsetError>(look.used())
    })?;
    let changes = own_lineage(done.changes, &done.body, other_changes, t < 0.0);
    // The steps before, the offset's and the Boolean's reports all stand (row `PF3482`).
    let mut report = before.then(other_report).then(done.report.kind());
    report.extend(Report::empty(looked));
    Ok(Done::new(done.body, changes, report))
}

/// The face of the offset `other` that each of the openings `opened` of `body` was joined into, where it is gone
/// from the offset and that face is one, and the work. Of a joined body only the openings left `whole` are
/// looked at. A wall of the offset that comes to stand the resolution from an opening is one plane with it
/// (`crate::planar`), so the offset ends on that wall as on the opening, though the two stand apart.
///
/// The wall is the face the opening became, or each of them where it was split. An opening that lands within a wall touches nothing of that
/// wall's outline, and no face names it: then it is the wall over a place inside the opening. Either is stated
/// only where the two face the same way and no place of the opening is farther from the wall's plane than one
/// place is wide, planes and flat nets by the same measure.
fn joined_into(
    body: &Brep,
    (opened, whole): (&BTreeSet<FaceId>, Option<&BTreeSet<FaceId>>),
    other: &Done<Offset>,
    cx: &mut Cx<'_>,
) -> Result<(Vec<(FaceId, FaceId)>, u64), OffsetError> {
    let zone = body.resolution().zone();
    cx.own_budget(|budget, cx| {
        let stop = cx.stop;
        let mut gone = Vec::new();
        for &o in opened {
            pay(budget, 1, stop)?;
            if whole.is_none_or(|w| w.contains(&o)) && other.body.face(o).is_none() {
                gone.push(o);
            }
        }
        if gone.is_empty() {
            return Ok((Vec::new(), budget.used()));
        }
        let kept = (other.changes.faces).kept_index(|n| pay(budget, n, stop))?;
        let mut into = Vec::new();
        for o in gone {
            pay(budget, 1, stop)?;
            let Some(face) = body.face(o) else { continue };
            // the look and the box count the uses, loop by loop
            for l in face.loops() {
                pay(budget, 1 + l.uses().len(), stop)?;
            }
            let look = |n: u64| pay(budget, usize::try_from(n).unwrap_or(usize::MAX), stop);
            let (Some(at), Some(over)) = (face.inner_point_by(look)?, face.bounding_box()) else {
                continue;
            };
            // What the opening and the wall may be apart is shared out, so that what is stated is one place to
            // the cut too all over the opening: a quarter of the rounding a coincidence allows for how flat the
            // opening is, a quarter for the wall, and the rest for the two planes.
            let (low, high) = (over.min(), over.max());
            let far = [low.x, low.y, low.z, high.x, high.y, high.z];
            let far = far.into_iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            let round = rounding_of_copies(far).mm();
            let (flat, near) = (0.25 * round, zone.mm() + 0.5 * round);
            let most = |a: f64, lo: f64, hi: f64| (a - lo).abs().max((hi - a).abs());
            let reach = Vec3::new(
                most(at.x, low.x, high.x),
                most(at.y, low.y, high.y),
                most(at.z, low.z, high.z),
            )
            .length();
            let Some((_, n)) = crate::between::flat_face(face, flat, budget, stop)? else {
                continue;
            };
            // The place on the wall's plane under `at`, where no place of the opening is farther from it.
            let beside = |g: scx_brep::Face<'_>, budget: &mut Budget| {
                let Some((p, m)) = crate::between::flat_face(g, flat, budget, stop)? else {
                    return Ok(None);
                };
                let (high, turn) = ((at - p).dot(m), n.cross(m).length());
                let one = n.dot(m) > 0.0 && high.abs() + turn * reach <= near;
                Ok::<_, OffsetError>(one.then(|| at - m * high))
            };
            let mut named = false;
            for f in kept.of(o) {
                pay(budget, 1, stop)?;
                named = true;
                if let Some(g) = other.body.face(f)
                    && beside(g, budget)?.is_some()
                {
                    into.push((o, f));
                }
            }
            if named {
                continue;
            }
            for g in other.body.faces() {
                pay(budget, 1, stop)?;
                let Some(under) = beside(g, budget)? else {
                    continue;
                };
                // its uses and their stored points, a line's two, loop by loop; then the boundary, and the look
                for l in g.loops() {
                    pay(budget, 3 * l.uses().len(), stop)?;
                }
                let mut look = |n: u64| pay(budget, usize::try_from(n).unwrap_or(usize::MAX), stop);
                g.uv_box_by(&mut look)?;
                let side = if let Surface::Plane(plane) = g.surface() {
                    let (frame, d) = (plane.frame(), at - plane.frame().origin());
                    let on = Point2::new(d.dot(frame.x().as_vec()), d.dot(frame.y().as_vec()));
                    g.contains_uv_by(on, look)?
                } else {
                    match scx_bodyq::face_uv(&other.body, g.id(), under, budget, stop) {
                        Ok(foot) => foot.side,
                        Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
                        Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
                        // no foot is read there, so nothing is stated of it
                        Err(_) => None,
                    }
                };
                if side == Some(UvSide::Inside) {
                    into.push((o, g.id()));
                    break;
                }
            }
        }
        Ok((into, budget.used()))
    })
}

/// Why an outward shell of `body` was refused for a contact, `refused`: [`ShellWhy::HollowTouches`] where
/// the shell made, `done`, is shown to touch itself along an edge of `body` that `body` touches itself
/// along, all its walls there the body's own, which is the hollow (row `PF12294`). Any other contact
/// keeps its own cause and place. The look is out of `look`.
fn hollow_touches(
    body: &Brep,
    done: &Done<NoItems>,
    refused: OffsetError,
    look: &mut Budget,
    stop: &Stop,
) -> OffsetError {
    // the body is what was taken off, the second operand
    let of_body = |o: &Origin| match o {
        Origin::Operand(op, x) if op.raw() == 1 => Some(*x),
        _ => None,
    };
    let lines = match scx_local::touching_edges(&done.body, look, stop) {
        Ok(lines) => lines,
        Err(e) => return OffsetError::of_read(e),
    };
    for e in lines.into_iter().filter_map(|e| done.body.edge(e)) {
        let was = (done.changes.edges.origins(e.id()).into_iter())
            .flat_map(|of| of.iter())
            .find_map(|o| match of_body(o)? {
                Entity::Edge(e) => body.edge(e).filter(|e| e.fins().len() > 2),
                _ => None,
            });
        let Some(was) = was else {
            continue;
        };
        let walls: BTreeSet<FaceId> = was.fins().map(|f| f.face).collect();
        let own = e.fins().all(|f| {
            (done.changes.faces.origins(f.face).into_iter())
                .flat_map(|of| of.iter())
                .any(|o| matches!(of_body(o), Some(Entity::Face(f)) if walls.contains(&f)))
        });
        if own {
            let edge = was.id();
            return OffsetError::Unsupported(OffsetUnsupported::Shell(ShellWhy::HollowTouches {
                edge,
            }));
        }
    }
    refused
}

/// Whether the Boolean `done` opened a line its operands touch along: such a line is no edge of the
/// result, so it cannot be told from one that was there before.
pub(crate) fn opened_a_line(done: &Done<NoItems>) -> bool {
    let how = scx_brep::op::Removal::Opened;
    (done.report.warnings.iter()).any(|w| {
        w.kind == WarningKind::FeatureRemoved { how } && matches!(w.entity, Entity::Edge(_))
    })
}

/// Refuses `done`, the Boolean of a shell of `body`, where its walls meet along a line ([`uncontacted`]).
/// With `inward` the Boolean takes the cavity off `body`, and an edge `body` touches itself along stays
/// as it was (row `PF12294`): the cavity stands the wall away from it. Only a piece of such an edge with
/// the same faces is let through ([`touches_as_before`]), so a cavity that comes to touch a wall or
/// itself is refused as before.
///
/// A result with no contact is let through at once; the rest of the look is out of `look`.
///
/// # Errors
///
/// The contact, and [`OffsetError::Stopped`] and [`OffsetError::Exhausted`], which are none.
pub(crate) fn no_new_contact(
    body: &Brep,
    done: &Done<NoItems>,
    inward: bool,
    look: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetError> {
    let refused = match uncontacted(done) {
        Ok(()) => return Ok(()),
        Err(e) => OffsetError::Boolean(e),
    };
    if !inward || opened_a_line(done) {
        return Err(refused);
    }
    crate::by_shell::touches_as_before(body, &done.body, &done.changes, look, stop)
}

/// Whether the shell of `body` by `t` with the faces `opened` open, made as `made`, lost its
/// cavity: an inward wall with no face open bounds a cavity of its own, a region more than the
/// body had, so a result with no more regions than the body lost the offset's walls and is
/// refused ([`ShellWhy::NoCavity`]), never given back as the solid (the pin's `shell_with`,
/// #29729, issue #29727, row `PF4751`). O(1): two region counts.
fn lost_cavity(body: &Brep, made: &Brep, opened: &BTreeSet<FaceId>, t: f64) -> bool {
    t < 0.0 && opened.is_empty() && made.regions().len() <= body.regions().len()
}

/// The changes of the shell's Boolean of the body and its offset (an edit of the body,
/// whose changes are `offset`) as the shell's own, a one-operand call's (PF1701): no origin
/// names an operand and no coincidence is listed. `made` is the Boolean's result.
///
/// Inward (`body_first`) the Boolean edits the body and takes the offset as its operand 1:
/// an entity it took from the offset is the offset of the body's entity it stands for
/// ([`offset_origins`]), as the direct writer declares its copies. Outward it edits the
/// offset and takes the body: its changes follow the offset's ([`Changes::then`]), and an
/// entity it took from the body is a piece of the body's entity of that id.
pub(crate) fn own_lineage(
    changes: Changes,
    made: &Brep,
    offset: &Changes,
    body_first: bool,
) -> Changes {
    let operand = |x: Entity| {
        if body_first {
            offset_origins(offset, x)
        } else {
            vec![Origin::of(x).unwrap_or(Origin::Free)]
        }
    };
    let changes = operands_as(changes, operand);
    if body_first {
        changes
    } else {
        offset.clone().then(changes, made, |o| o)
    }
}

/// `changes` with every origin naming an operand's entity `x` replaced by `as_own(x)`, and
/// no coincidence (an operand's entity found on the body's) listed.
pub(crate) fn operands_as(mut changes: Changes, as_own: impl Fn(Entity) -> Vec<Origin>) -> Changes {
    changes.map_operand_origins(|_, x| as_own(x));
    changes
}

/// A shell's changes as a one-operand call's (PF1701). A route that builds the shell from
/// bodies of its own making (a cavity cut from the body by a Boolean, a part moved and put
/// back) may leave origins naming those bodies' entities as an operand's; the caller has
/// none of those bodies, so such an entity is new to it (`Free`). [`by_boolean`] names its
/// cavity's entities for what they stand for first ([`own_lineage`]).
pub(crate) fn one_operand(changes: Changes) -> Changes {
    operands_as(changes, |_| vec![Origin::Free])
}

/// What the offset's entity `x` stands for in the body it was offset from, as offsets: a
/// kept entity the body's of that id, a new one what it came from (`offset`, the offset's
/// changes).
pub(crate) fn offset_origins(offset: &Changes, x: Entity) -> Vec<Origin> {
    let made = match x {
        Entity::Face(f) => offset.faces.origins(f),
        Entity::Edge(e) => offset.edges.origins(e),
        Entity::Vertex(v) => offset.vertices.origins(v),
        Entity::Region(_) | Entity::Shell(_) => return vec![Origin::Free],
    };
    let Some(made) = made else {
        return vec![Origin::Offset(x)];
    };
    made.iter()
        .map(|&o| match o {
            Origin::Face(f) => Origin::Offset(Entity::Face(f)),
            Origin::Edge(e) => Origin::Offset(Entity::Edge(e)),
            Origin::Vertex(v) => Origin::Offset(Entity::Vertex(v)),
            Origin::Offset(e) => Origin::Offset(e),
            Origin::Operand(..) | Origin::Free => Origin::Free,
        })
        .collect()
}

/// The Boolean `a op b` for an offset or a shell, which is a manifold solid: a result with
/// an edge contact (an edge of more than two fins, D5, or one the build opened) is refused by
/// name (`BO31c`).
pub(crate) fn solid_boolean(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    let done = boolean(a, b, op, cx)?;
    uncontacted(&done)?;
    Ok(done)
}

/// The shell of a body with a boss that stands over an edge ([`crate::straddle`]), after the attempts
/// `tried` and `looked` readings, on one budget with them; `None` where there is no such boss, or a step
/// refuses.
fn over_an_edge(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    t: f64,
    tried: &Tried,
    looked: u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    if t >= 0.0 {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let refused = tried.refused(cx);
    budget.record(refused.spent.saturating_add(looked));
    let Some(other) = crate::straddle::cavity(body, opened, -t, &mut budget, cx)? else {
        return Ok(None);
    };
    let made = cx.metered(&mut budget, |cx| {
        by_boolean(outer, &other, t, Report::empty(0), cx)
    });
    if made.is_err() {
        let Report { work, .. } = other.report;
        cx.scratch.note_unreported(work);
    }
    match made {
        Err(e) => crate::features::kept(e),
        Ok(done) => Ok(Some(refused.told(done, cx))),
    }
}

/// The shell by the feature split (`crate::features`) where the offset's refusal `e` is a
/// change of topology; otherwise, or where the split declines, `e` as the wall's refusal.
fn by_features(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    thickness: Length,
    join: Join,
    e: OffsetError,
    look: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    if !matches!(
        e,
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
    ) {
        return Err(wall(e, thickness, body));
    }
    crate::features::shell_by_features(body, None, opened, outer, thickness, join, look, cx)?
        .ok_or_else(|| wall(e, thickness, body))
}

/// Whether the offset's refusal is a change of topology the plane reading may settle.
pub(crate) fn reshapes(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
            | OffsetError::WallsTouch { .. }
            | OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
                ReplaceRefusal::ConePastApex { .. } | ReplaceRefusal::ClosesBand { .. }
            )))
    )
}

/// Whether the offset was refused because an arc's moved ends passed each other.
const fn ends_passed(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
            ReplaceRefusal::EndsPassed { .. }
        )))
    )
}

/// Whether the offset's refusal is a screw sweep's offset reaching a focal fold of its flank, or
/// one not proved either way (the pin's `OffsetFailure::Folds` and `NotCertified`, two of
/// `refused_for_a_thin_feature`'s causes). A spline face's offset not proved clear of a fold is
/// no refusal here: it is built with its proof owed.
const fn screw_may_fold(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Faces(OffsetFacesError::Face {
            cause: OffsetSurfaceError::Surface(SurfaceOffsetError::Screwed(
                scx_surface::ScrewedError::Fold { .. } | scx_surface::ScrewedError::NotRegular
            )),
            ..
        })
    )
}

/// Whether the offset's refusal is a face's surface collapsing (a round's radius, a
/// cylinder's), which the plane reading may settle by dropping the face.
pub(crate) const fn collapses(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Faces(OffsetFacesError::Face {
            cause: OffsetSurfaceError::Collapses { .. },
            ..
        })
    )
}

/// The offset's refusal as the shell's, for a shell of `body`: a collapse is the wall's room.
///
/// A face's collapse names the distance `at` where its collapsing size (a radius, a tube's,
/// a round's, a radius of curvature) reaches zero, and the room is [`room`] of it; a fold's
/// room is `at` itself, unshifted (an upper bound, PF3342).
pub(crate) fn wall(e: OffsetError, thickness: Length, body: &Brep) -> OffsetError {
    let asked = Length::from_mm(thickness.mm().abs());
    match e {
        // A collapse's overshoot does not give the wall at which the walls meet where a face
        // stays (an open one): no numeric room here (zzJN Q2); [`hollow`] names it from the
        // moved supports, and a refusal without one is named by the room test (`NoRoom`).
        OffsetError::Faces(OffsetFacesError::Face {
            face,
            cause: OffsetSurfaceError::Collapses { part, at, .. },
        }) => OffsetError::WallTooThin {
            face: Some(face),
            // A fold's room is the wall at which it folds, an upper bound (PF3342, sampled);
            // a collapse's is a wall that builds, `at` less two zones (PF3061).
            room: if matches!(part, Part::Fold { .. }) {
                Length::from_mm(at.abs())
            } else {
                room(at.abs(), body)
            },
            asked,
            limit: if matches!(part, Part::Fold { .. }) {
                WallLimit::Fold
            } else {
                WallLimit::Room
            },
        },
        OffsetError::Faces(OffsetFacesError::Face {
            face,
            cause:
                OffsetSurfaceError::Surface(SurfaceOffsetError::Definition(
                    ProceduralError::Unbounded { cell },
                )),
        }) => OffsetError::ContinuationUndefined {
            face,
            wall: asked,
            cell,
        },
        other => other,
    }
}

/// The largest wall named for a face whose collapsing size reaches zero at a wall of `at`
/// (row PF3061, SolidCraft #20781; the coordinator's 12-12 margin ruling): `at` less two zones.
///
/// No wall near `at` builds a cavity: a cavity whose collapsing size is under half the zone
/// (its diameter under the zone) lies within half the zone of its axis, one line by the
/// resolution, and is gone ([`cavity_gone`], row PF3289; the pin's own collapse test,
/// `Cone::offset_collapses`, refuses a moved radius under `approx_tol3d`'s default
/// `zone_tol_3d / 2`). From half a zone to one zone (the cavity's diameter within the
/// intersection tolerance) the shell's Boolean keeps or drops the cavity by the rounding of
/// the moved surface's points, by where the body stands (measured), so a rod's wall there is
/// refused naming this room (`RodCavity::Unbuilt`), and past the faces [`cavity_gone`] reads
/// which side a wall lands on is left to that rounding. The named wall must
/// build wherever the body stands, so it keeps the cavity a full zone clear of that band: the
/// second zone is a margin derived from the resolution, not a tuning constant. Not the pin's
/// `5 tol` (the pin refuses its own neighbourhood there, and SolidCraft's hint, 0.95 of it,
/// was found by trying).
fn room(at: f64, body: &Brep) -> Length {
    Length::from_mm((at - 2.0 * body.resolution().zone().mm()).max(0.0))
}

/// What the shell of `decide` by `t` leaves of its cavity where [`cavity_gone`] decides it up
/// front, answered for `body`: `body` itself, or the body whose rounds the wall drops
/// (`crate::drop`), whose cavity is `decide`'s (the rounds' offsets are not in the cavity's
/// source). `decide_opened` are the open faces of `decide`, `opened` those of `body`. `region` is `body`'s solid region, named where the walls meet with no face open.
/// `None` where nothing is decided up front. With `cx` given (the shell of `decide` itself),
/// a rod's cavity from the zone to two zones across is written in closed form (row PF3398,
/// [`band`]); without it, or where it cannot be written so, its wall is refused naming the
/// room.
pub(crate) fn decided(
    decide: &Brep,
    decide_opened: &BTreeSet<FaceId>,
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    region: RegionId,
    t: f64,
    join: Join,
    cx: Option<&mut Cx<'_>>,
) -> Option<Result<Done<Shelled>, OffsetError>> {
    Some(match cavity_gone(decide, decide_opened, t, join)? {
        // With no face open no pick names it: the rod's wall does (`CavityGone`).
        RodCavity::Gone(face) => Ok(cavity_left_out(
            body,
            opened,
            Entity::Face(face),
            NotHonoured::ShellCavityGone { face },
        )),
        // The end walls meet: as where the offset finds them meeting (row `PF3129`).
        RodCavity::Flat => Ok(cavity_left_out(
            body,
            opened,
            Entity::Region(region),
            NotHonoured::ShellWallsMeet,
        )),
        RodCavity::Band { face, at } => {
            let written = cx.and_then(|cx| {
                let (walls, c) = rod(body, opened)?;
                band::built(body, &walls, &c, opened, t.abs(), pair(body).ok()?, cx)
            });
            written.unwrap_or(Err(OffsetError::WallTooThin {
                face: Some(face),
                room: room(at, body),
                asked: Length::from_mm(t.abs()),
                limit: WallLimit::Room,
            }))
        }
        RodCavity::Room { face, at } => Err(OffsetError::WallTooThin {
            face,
            room: room(at, body),
            asked: Length::from_mm(t.abs()),
            limit: WallLimit::Room,
        }),
    })
}

/// What the inward shell by `t < 0` leaves of a rod's or a ball's cavity, decided once from
/// the cavity's size against the resolution, from closed forms before any offset (rows
/// PF3289, PF3415 to PF3418, the owner's 12-12 ruling: geometry under the resolution does not
/// exist); `None` where no certificate below holds or the cavity is left to the offset.
///
/// **Rod certificate.** Faces `W` (one or more: a cylinder split into faces, an extrude of two
/// arcs, PF3416) all on one cylinder of radius `r` (equal radii and one axis, decided exactly),
/// each holding the body's material inside and not open, and every other face a plane every
/// edge of which is an edge of a face of `W` (a rod, its ends cut square or slanted). Each
/// plane face lies in the hull of its edges, which lie on the cylinder, so the body is the
/// solid cylinder cut by the planes' sides: the intersection of its faces' sides. The sharp
/// shell's cavity is then the intersection of the closed faces' sides moved by the wall
/// (`crate::regions`), inside the solid cylinder of radius `r - |t|` about the axis. Where its
/// diameter `2 (r - |t|)` is under the zone (the coordinator's 12-12 measure: a full thickness
/// strictly under the zone; at the zone the cavity stays), every point of the cavity is within
/// half the zone of one line: thinner than the resolution at every point, [`RodCavity::Gone`].
/// The rounded wall's cavity ([`Join::Round`]) is the body's erosion by `|t|`, every point at
/// least `|t|` from each closed face. Every point `p` of the rod at a distance `rho` from the
/// axis has the point of the cylinder `r - rho` away square to the axis; the segment to it
/// leaves the body through a closed face unless it crosses an open one, which it cannot where
/// every open face is a plane square to the axis (the segment runs parallel to it). So such a
/// `p` with `rho > r - |t|` is nearer than the wall to a closed face, and the rounded cavity
/// too lies within `r - |t|` of the axis (row PF3334). With no face open it holds as for the
/// sharp cavity, which holds the erosion.
///
/// **One slanted open face** (row PF3360). Beside a plane `P` slanted to the axis the rounded
/// cavity reaches further from the axis (about `sqrt(2 r (r - |t|))`), but it stays thin: it
/// lies within `r - |t|` of the plane through the axis square to `P`. Take `x` along `P`'s
/// outward normal less its part along the axis (not zero: `P` is slanted) and `y` square to `x`
/// and the axis, both measured from the axis in the section square to it through a point `p` of
/// the rod. Every point `q` of the cylinder in that section with `x_q <= x_p` lies inside `P`'s
/// half-space, as `p` does, and so does the segment `p q`, which also stays in the solid
/// cylinder and inside every square open plane (it runs parallel to them): it leaves the rod,
/// if at all before `q`, through a closed plane face, and otherwise ends on the wall. Either way
/// a closed face lies within `|p q|` of `p`. Where `x_p <= 0` the radial point (`x_q = r x_p /
/// rho <= x_p`) gives `r - rho`; where `x_p > 0` the point `(x_p, +-sqrt(r^2 - x_p^2))` on the
/// side of `p` gives `sqrt(r^2 - x_p^2) - |y_p|`. So a point of the cavity, at least `|t|` from
/// every closed face, has `|y_p| <= r - |t|` both ways: the whole cavity lies in a slab
/// `2 (r - |t|)` thick, and a diameter under the zone is gone as above. Only the gone arm is
/// read for it; a thicker cavity keeps main's route.
///
/// **Square ends.** Where every plane face is square to the axis (decided exactly), the
/// cavity of either join is the solid cylinder of radius `r - |t|` between the end planes,
/// each closed one moved in by `|t|`, of length `len` along the axis ([`ends`]): its full
/// thickness is the lesser of `2 (r - |t|)` and `len`. A wall that leaves no such cylinder
/// (`r - |t|` or `len` negative: a wall past the radius, or a disc whose end walls cross) holds
/// no cavity, [`RodCavity::Room`] naming the wall at which it vanishes, the lesser of `r` and
/// the end walls' meeting (PF3415, PF3418: the radius alone does not build on a disc thinner
/// than it); one whose `len` is under the zone (the end walls just meet, a flat disc) is gone,
/// [`RodCavity::Flat`]. `len` is read in floats: within rounding of the exact length, as the
/// convex reach's thickness is (`crate::reach`), not exact on the given floats as the radial
/// test is.
///
/// **Band.** A diameter from the zone to the intersection tolerance (two zones) stays, but no
/// face of it stands clear of its axis by the tolerance the Boolean separates surfaces by,
/// which then keeps or drops it by the rounding of its points (measured: radius 1 at the
/// origin dropped it silently from half a zone to one, radius 0.3 at (1000, -700, 300) built
/// it at one; the closed and rounded routes refused `NoSolid` and `TopologyChanges`). So it is
/// decided here from the moved end planes ([`band::rims_apart`]): where its rims stand at
/// least the zone apart it is [`RodCavity::Band`], written in closed form ([`band`], row
/// PF3398) or else refused naming the room; where they stand under the zone apart along
/// every generator the cavity is thinner than the zone between its ends, gone as a square
/// disc's under the zone is ([`RodCavity::Flat`], shell-cavity-review-1 F1); where only along
/// some (a wedge, under the zone at its thinnest generator, past it at its thickest) a part
/// past the zone stays, so it is not gone whole but refused naming the room, as the pin
/// refuses it (PF3398 fix round; building that part is row PF3889). The rims' least distance
/// is the least gap along a generator times the lesser `|n . z|` of the ends, not the gap
/// along the generator or the axis, which overstates it beside a slanted end; their greatest
/// the greatest gap times the greater `|n . z|` ([`band::Apart`]). Where the moved ends cross inside the
/// cavity's cylinder the band is refused where its length along the axis ([`axial_length`])
/// is at least the zone, and otherwise (no cavity stays, shell-review-3 F1) the general route
/// answers.
///
/// **Ball certificate** (PF3417). Every face on one sphere of radius `r` (equal radii and one
/// centre, exactly), holding the material inside, none open: the body is the ball, and the
/// cavity of either join the ball of radius `r - |t|`. Its diameter under the zone is gone
/// ([`RodCavity::Flat`]: the solid region named, as where the walls meet at its centre);
/// at or above the zone across it is left to the offset (`None`), with no band: the cavity's
/// sphere stands clear of every other surface, and the offset builds it exactly from half a
/// zone of radius on (shell-review-1: two faces, two shells, Full clean, the closed-form
/// volume, at the origin and far off). Where the cavity vanishes (`r - |t|` negative) it is
/// left to the offset as before.
///
/// **Post certificate** (row PF3353): a rod standing on a plate, which is not the intersection
/// of its faces' sides, read by [`post`]; only its gone arm.
pub(crate) fn cavity_gone(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    join: Join,
) -> Option<RodCavity> {
    if t >= 0.0 {
        return None;
    }
    let zone = body.resolution().zone().mm();
    let xsect = body.resolution().xsect().mm();
    let w = t.abs();
    if let Some(r) = ball(body, opened) {
        let left = r - w;
        // the cavity's diameter `2 left` under the zone, exact as the rod's (Sterbenz); at or
        // above it the offset builds the cavity's sphere (no band for the ball, shell-review-1);
        // closed, so the solid region is named, as where a ball's walls meet at its centre
        // (walls crossing by under the zone, `2 left` above `-zone`, are gone too: one band
        // about the meeting, row PF6010)
        return (2.0 * left > -zone && 2.0 * left < zone).then_some(RodCavity::Flat);
    }
    let Some((walls, c)) = rod(body, opened) else {
        return tube(body, opened, w, zone).or_else(|| post(body, opened, w));
    };
    let face = *walls.first()?;
    let r = c.radius().mm();
    let left = r - w;
    let z = c.frame().z().as_vec();
    let square_to_axis = |g: scx_brep::Face<'_>| match g.surface() {
        Surface::Plane(p) => {
            let n = p.frame().z().as_vec();
            scx_num::predicates::cross_is_zero(Point3::ORIGIN, Point3::new(n.x, n.y, n.z), z)
        }
        _ => false,
    };
    // the open faces not square to the axis (decided exactly); every open face of a rod is a
    // plane
    let slanted = opened
        .iter()
        .filter(|id| !body.face(**id).is_some_and(square_to_axis))
        .count();
    if join == Join::Round && slanted > 0 {
        // One slanted open face: the rounded cavity lies within `r - |t|` of the plane through
        // the axis square to that face (the slab bound of the doc), so a diameter under the
        // zone is gone (row PF3360); anything thicker keeps main's route.
        return (slanted == 1
            && 2.0 * left > -zone
            && 2.0 * left < zone
            && !crossed(body, &walls, &c, opened, t, zone))
        .then_some(RodCavity::Gone(face));
    }
    let square = body
        .faces()
        .filter(|g| !walls.contains(&g.id()))
        .all(square_to_axis);
    let ends = if square {
        ends(body, &walls, &c, opened, w)
    } else {
        None
    };
    // (the cavity's length along the axis, the wall at which the end walls meet)
    // (walls crossing by under the zone are the meeting's band, gone below: row PF6010)
    if let Some((len, meet)) = ends
        && (2.0 * left <= -zone || len <= -zone)
    {
        return Some(RodCavity::Room {
            face: (r <= meet).then_some(face),
            at: r.min(meet),
        });
    }
    // the cavity's diameter `2 left` under the zone (exact: `left` is exact near `|t| = r`,
    // Sterbenz, and doubling is exact); at the zone it stays (the coordinator's 12-12 measure)
    if 2.0 * left <= -zone {
        return None;
    }
    // a crossed limiting dimension outranks a near-zero one (zzJN Q2): where the moved ends
    // miss each other on the axis by the zone or more (slanted ends, unread by [`ends`]) no
    // cavity stays to be gone, and the general route answers
    if 2.0 * left < zone {
        return (!crossed(body, &walls, &c, opened, t, zone)).then_some(RodCavity::Gone(face));
    }
    if let Some((len, _)) = ends
        && len < zone
    {
        return Some(RodCavity::Flat);
    }
    // up to the intersection tolerance: written in closed form where its rims stand at least
    // the zone apart (shell-cavity-review-1 F1: the true distance, not the gap along a
    // generator); gone where they stand closer along every generator, the cavity thinner
    // than the zone between its ends as a square disc's under the zone is (`Flat`, the 12-12
    // sub-resolution ruling)
    if left > 0.5 * xsect {
        return None;
    }
    let band = RodCavity::Band {
        face,
        at: ends.map_or(r, |(_, meet)| r.min(meet)),
    };
    match band::rims_apart(body, &walls, &c, opened, w) {
        Some(d) if d.least >= zone => Some(band),
        // under the zone along every generator: gone
        Some(d) if d.least >= 0.0 && d.most < zone => Some(RodCavity::Flat),
        // under the zone only along some (a wedge at its thinnest generator): a part past the
        // zone stays, so it is not gone whole; refused naming the room, as the pin refuses it
        // (PF3398 fix round; building the part past the zone is row PF3889)
        Some(d) if d.least >= 0.0 => Some(band),
        // the moved ends cross inside the cavity's cylinder, or no single end each way: it
        // stays where it stays along the axis (shell-review-3 F1: where the moved end planes
        // leave the axis a length under the zone no cavity stays, and the general route
        // answers), and is refused naming the room
        _ => axial_length(body, &walls, &c, opened, t)
            .is_some_and(|len| len >= zone)
            .then_some(band),
    }
}

/// The faces of `body` on one cylinder (the first's), holding its material inside, none of them
/// open, and that cylinder, where every other face is a plane and every edge is on one of them
/// (the rod certificate of [`cavity_gone`]); `None` otherwise. One cylinder: equal radii and
/// one axis, decided exactly.
fn rod(body: &Brep, opened: &BTreeSet<FaceId>) -> Option<(Vec<FaceId>, scx_surface::Cylinder)> {
    let mut walls: Vec<FaceId> = Vec::new();
    let mut on: Option<&scx_surface::Cylinder> = None;
    for f in body.faces() {
        match f.surface() {
            Surface::Plane(_) => {}
            Surface::Cylinder(c) if !opened.contains(&f.id()) && holds_inside(f, c) => {
                if let Some(first) = on {
                    let (a, b) = (first.frame(), c.frame());
                    let za = a.z().as_vec();
                    let zb = b.z().as_vec();
                    let one = c.radius() == first.radius()
                        && scx_num::predicates::cross_is_zero(
                            Point3::ORIGIN,
                            Point3::new(zb.x, zb.y, zb.z),
                            za,
                        )
                        && scx_num::predicates::cross_is_zero(a.origin(), b.origin(), za);
                    if !one {
                        return None;
                    }
                } else {
                    on = Some(c);
                }
                walls.push(f.id());
            }
            _ => return None,
        }
    }
    let c = *on?;
    body.edges()
        .all(|e| e.fins().any(|fin| walls.contains(&fin.face)))
        .then_some((walls, c))
}

/// The tube certificate of [`cavity_gone`] (row PF6010): what the inward shell by a wall of
/// `w` leaves of a tube's cavity, decided from closed forms before any offset.
///
/// **The body.** Faces on two cylinders of one axis (decided exactly), radii `R > r`: the outer
/// holding the material inside, the inner outside, none of them open; every other face a plane
/// square to the axis (exactly), one facing each way along it ([`ends`]), every edge an edge of
/// a cylinder face. Each plane is then bounded by circles of the two cylinders, so the body is
/// the annulus `r..R` between the two planes.
///
/// **The cavity.** Either join's cavity lies in the points at least `w` from every closed face:
/// the annulus `r + w .. R - w` between the closed planes moved in by `w` (an open plane not
/// moved), so its full thickness is the lesser of its radial width `(R - r) - 2 w` and its
/// length along the axis ([`ends`]), read in floats as the rod's length is. Where that is
/// under the zone either way the walls meet: the cavity is gone ([`RodCavity::Flat`], the 12-12
/// sub-resolution ruling, rows PF3129, PF6010); where the walls cross by the zone or more no
/// cavity stays and the wall is refused naming the room of the wall at which they meet
/// ([`RodCavity::Room`]: half the radial width, or the end walls' meeting where that comes
/// first); a cavity the zone thick or more is the offset's (`None`). Before this the offset
/// of walls just crossing built the tube inside out (a `Defect`), and of walls meeting returned
/// the body with no warning.
fn tube(body: &Brep, opened: &BTreeSet<FaceId>, w: f64, zone: f64) -> Option<RodCavity> {
    let mut outer: Option<(&scx_surface::Cylinder, Vec<FaceId>)> = None;
    let mut inner: Option<(&scx_surface::Cylinder, Vec<FaceId>)> = None;
    for f in body.faces() {
        match f.surface() {
            Surface::Plane(_) => {}
            Surface::Cylinder(c) if !opened.contains(&f.id()) => {
                let slot = if held(f, c)? { &mut outer } else { &mut inner };
                match slot {
                    Some((first, faces)) => {
                        if !one_cylinder(first, c) {
                            return None;
                        }
                        faces.push(f.id());
                    }
                    None => *slot = Some((c, vec![f.id()])),
                }
            }
            _ => return None,
        }
    }
    let ((oc, of), (ic, inf)) = (outer?, inner?);
    let (fo, fi) = (oc.frame(), ic.frame());
    let z = fo.z().as_vec();
    let zi = fi.z().as_vec();
    let coaxial =
        scx_num::predicates::cross_is_zero(Point3::ORIGIN, Point3::new(zi.x, zi.y, zi.z), z)
            && scx_num::predicates::cross_is_zero(fo.origin(), fi.origin(), z);
    let (big, small) = (oc.radius().mm(), ic.radius().mm());
    if !coaxial || small >= big {
        return None;
    }
    let walls: Vec<FaceId> = of.iter().chain(&inf).copied().collect();
    let square = body
        .faces()
        .filter(|g| !walls.contains(&g.id()))
        .all(|g| match g.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                scx_num::predicates::cross_is_zero(Point3::ORIGIN, Point3::new(n.x, n.y, n.z), z)
            }
            _ => false,
        });
    let bounded = body
        .edges()
        .all(|e| e.fins().any(|fin| walls.contains(&fin.face)));
    if !square || !bounded {
        return None;
    }
    let (len, meet) = ends(body, &walls, oc, opened, w)?;
    let across = (big - small) - 2.0 * w;
    let thick = across.min(len);
    if thick >= zone {
        return None;
    }
    if thick > -zone {
        return Some(RodCavity::Flat);
    }
    let half = 0.5 * (big - small);
    Some(RodCavity::Room {
        face: (half <= meet).then(|| of.first().copied()).flatten(),
        at: half.min(meet),
    })
}

/// Whether `a` and `b` are one cylinder: equal radii and one axis, decided exactly.
fn one_cylinder(a: &scx_surface::Cylinder, b: &scx_surface::Cylinder) -> bool {
    let (fa, fb) = (a.frame(), b.frame());
    let za = fa.z().as_vec();
    let zb = fb.z().as_vec();
    a.radius() == b.radius()
        && scx_num::predicates::cross_is_zero(Point3::ORIGIN, Point3::new(zb.x, zb.y, zb.z), za)
        && scx_num::predicates::cross_is_zero(fa.origin(), fb.origin(), za)
}

/// The post certificate of [`cavity_gone`] (row PF3353): what the inward shell by a wall of
/// `w` leaves of the cavity of a rod standing on a plate, `Gone` naming the rod's wall where
/// the whole cavity is thinner than the zone, `None` otherwise (main's route).
///
/// **The body.** With `a` the axis of a cylinder `C` of radius `r` and `zeta` the height along
/// it: the faces on `C` (the wall `W`, one or more faces, none open) hold the material inside;
/// one plane face square to `a` (the cap), every edge of it on `W`, faces away along `+a`; of
/// the rest, every face is either square to `a` (exactly two: the bottom `B`, facing `-a`, and
/// the top `T`, facing `+a`) or runs along `a` (a plane whose normal is square to `a`, or a
/// cylinder whose axis is along `a`: the plate's sides), all decided exactly. Every edge of
/// `W` is on `W`, `T` or the cap, at least one on `T`; every edge of a side is on `B`, `T` or a
/// side. Only the cap may be open. `B` lies below `T` and `T` below the cap (exact signs, as
/// heights `0 < h < H`). Then the sides and `W` are ruled along `a`, so every section of the
/// body square to `a` is bounded by them, and it changes only at the heights of `B`, `T` and the
/// cap: the sides' edges keep them within `[0, h]`, `W`'s within `[h, H]` (a face's height
/// is extreme on its edges). Between `h` and `H` the section is bounded by `W` alone, so it is
/// the disc of radius `r` (its boundary closed, its material inside); between `0` and `h` it is
/// one region `S`, with `B` its bottom and `T` the part of its top outside the disc. The disc
/// lies in `S`: an overhang's underside would be a third face square to `a`. The body is the
/// plate `S x [0, h]` and the post `disc x [h, H]`.
///
/// **The cavity.** Either join's wall holds every point of the body nearer than `w` to a
/// closed face (that is a wall of thickness `w`): the cavity lies in the set `E` of points at
/// least `w` from every closed face. A point `p` of the post (`zeta` in `(h, H)`, `rho` from
/// the axis) has the point of `W` square to the axis at `r - rho`, so in `E` it has
/// `rho <= r - w`. A point of the plate has `B` at `zeta` below it and, outside the disc, `T` at
/// `h - zeta` above it; with `h < 2 w` one of the two is nearer than `w`, so in `E` it lies
/// under the disc, `zeta >= w`, and the circle where `W` meets `T` is at most
/// `sqrt((r - rho)^2 + delta^2)` away, `delta = max(h - w, 0)`: in `E`, `rho <= r -
/// sqrt(w^2 - delta^2)`. That bound holds the post's too, so the whole cavity lies within it of
/// the axis, and it is gone where its diameter is under the zone: `w^2 - delta^2 > (r -
/// zone/2)^2`, decided on outward-rounded intervals (`h` is read from the planes' origins
/// along `a`), with `r - w >= 0` (a wall past the post's radius keeps main's route). A plate at
/// least `2 w` thick holds a cavity of its own: main's route.
fn post(body: &Brep, opened: &BTreeSet<FaceId>, w: f64) -> Option<RodCavity> {
    let mut tried: Vec<&scx_surface::Cylinder> = Vec::new();
    for f in body.faces() {
        let Surface::Cylinder(c) = f.surface() else {
            continue;
        };
        if opened.contains(&f.id())
            || !holds_inside(f, c)
            || tried.iter().any(|t| one_cylinder(t, c))
        {
            continue;
        }
        tried.push(c);
        if let Some(found) = post_on(body, opened, c, w) {
            return Some(found);
        }
    }
    None
}

/// [`post`] with the post's wall on the cylinder `c`.
fn post_on(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    c: &scx_surface::Cylinder,
    w: f64,
) -> Option<RodCavity> {
    use core::cmp::Ordering;
    use scx_num::predicates::{cross_is_zero, dot_sign};
    let a = c.frame().z().as_vec();
    let along = |v: Vec3| Point3::new(v.x, v.y, v.z);
    let walls: Vec<FaceId> = body
        .faces()
        .filter(|g| matches!(g.surface(), Surface::Cylinder(d) if one_cylinder(c, d)))
        .map(scx_brep::Face::id)
        .collect();
    if walls.iter().any(|g| {
        opened.contains(g)
            || !body.face(*g).is_some_and(|g| match g.surface() {
                Surface::Cylinder(d) => holds_inside(g, d),
                _ => false,
            })
    }) {
        return None;
    }
    let on_walls = |e: scx_brep::Edge<'_>| e.fins().any(|fin| walls.contains(&fin.face));
    let (mut bottom, mut top, mut cap) = (None, None, None);
    let mut sides: Vec<FaceId> = Vec::new();
    for g in body.faces().filter(|g| !walls.contains(&g.id())) {
        match g.surface() {
            Surface::Plane(pl) => {
                let n = along(pl.frame().z().as_vec());
                if cross_is_zero(Point3::ORIGIN, n, a) {
                    let solid = |side| g.shell(side).region().is_solid();
                    // the outward normal along `+a`: away from the material
                    let ahead = dot_sign(Point3::ORIGIN, n, a) == Ordering::Greater;
                    let up = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
                        (false, true) => ahead,
                        (true, false) => !ahead,
                        _ => return None,
                    };
                    let slot = match (g.uses().all(|u| on_walls(u.edge())), up) {
                        (true, true) => &mut cap,
                        (true, false) => return None,
                        (false, true) => &mut top,
                        (false, false) => &mut bottom,
                    };
                    if slot.replace((g.id(), pl.frame().origin())).is_some() {
                        return None;
                    }
                } else if dot_sign(Point3::ORIGIN, n, a) == Ordering::Equal {
                    sides.push(g.id());
                } else {
                    return None;
                }
            }
            Surface::Cylinder(d) => {
                if !cross_is_zero(Point3::ORIGIN, along(d.frame().z().as_vec()), a) {
                    return None;
                }
                sides.push(g.id());
            }
            _ => return None,
        }
    }
    let ((b, ob), (t, ot), (k, ok)) = (bottom?, top?, cap?);
    if opened.iter().any(|g| *g != k) {
        return None;
    }
    let edges_on = |f: FaceId, allowed: &dyn Fn(FaceId) -> bool| {
        body.face(f).is_some_and(|g| {
            g.uses()
                .all(|u| u.edge().fins().all(|fin| allowed(fin.face)))
        })
    };
    let wall_ok = |g: FaceId| walls.contains(&g) || g == t || g == k;
    let side_ok = |g: FaceId| g == b || g == t || sides.contains(&g);
    if !walls.iter().all(|&g| edges_on(g, &wall_ok))
        || !sides.iter().all(|&g| edges_on(g, &side_ok))
    {
        return None;
    }
    let stands = walls.iter().any(|&g| {
        body.face(g)
            .is_some_and(|g| g.uses().any(|u| u.edge().fins().any(|fin| fin.face == t)))
    });
    if !stands
        || dot_sign(ob, ot, a) != Ordering::Greater
        || dot_sign(ot, ok, a) != Ordering::Greater
    {
        return None;
    }
    let r = c.radius().mm();
    if r - w < 0.0 {
        return None;
    }
    // h: the plate's thickness, `a . (ot - ob) / |a|` on outward-rounded intervals
    let iv = Ivl::from;
    let d = [
        iv(ot.x) - iv(ob.x),
        iv(ot.y) - iv(ob.y),
        iv(ot.z) - iv(ob.z),
    ];
    let (ax, ay, az) = (iv(a.x), iv(a.y), iv(a.z));
    let len = (ax * ax + ay * ay + az * az).sqrt();
    let h = (d[0] * ax + d[1] * ay + d[2] * az) / len;
    let wi = iv(w);
    // the plate holds no cavity of its own: h < 2 w
    if !(wi + wi - h).is_positive() {
        return None;
    }
    // delta: an upper bound on max(h - w, 0)
    let di = iv((h - wi).hi.max(0.0));
    let zone = body.resolution().zone().mm();
    // the bound's radius under half the zone: sqrt(w^2 - delta^2) > r - zone / 2
    let m = iv(r) - iv(zone) * iv(0.5);
    let gone = m.hi <= 0.0 || (wi * wi - di * di - m * m).is_positive();
    if !gone {
        return None;
    }
    // The cavity's axial interval (zzJX 2): `B` moves up to `w` and a closed cap down to
    // `H - w`, so the cavity lies in `w <= zeta <= H - m w` (`m` one with the cap closed, zero
    // open). Where that interval is crossed by the zone or more no cavity stays to be gone (a
    // crossed dimension outranks a radius near zero, as the rod's): main's route answers.
    let e = [
        iv(ok.x) - iv(ob.x),
        iv(ok.y) - iv(ob.y),
        iv(ok.z) - iv(ob.z),
    ];
    let height = (e[0] * ax + e[1] * ay + e[2] * az) / len;
    let ends = if opened.contains(&k) { wi } else { wi + wi };
    if !(height - ends + iv(zone)).is_positive() {
        return None;
    }
    walls.first().map(|&f| RodCavity::Gone(f))
}

/// The sphere's radius where every face of `body` is on one sphere (equal radii and one
/// centre, exactly), holding the material inside, none open: the body is the ball (the ball
/// certificate of [`cavity_gone`]).
fn ball(body: &Brep, opened: &BTreeSet<FaceId>) -> Option<f64> {
    if !opened.is_empty() {
        return None;
    }
    let mut first: Option<&scx_surface::Sphere> = None;
    for f in body.faces() {
        let Surface::Sphere(s) = f.surface() else {
            return None;
        };
        if !crate::thin::holds_inside(f, s) {
            return None;
        }
        match first {
            None => first = Some(s),
            Some(a) => {
                if a.radius() != s.radius() || a.frame().origin() != s.frame().origin() {
                    return None;
                }
            }
        }
    }
    first.map(|s| s.radius().mm())
}

/// For a rod whose two plane faces are square to its axis (one at each end), the cavity's
/// length along the axis left by a wall of `w`, each closed end moved in by `w` and an open one
/// left (it runs out through it), and the wall at which the end walls meet (infinite where both
/// ends are open); `None` where the planes are not one at each end or a plane face is not solid
/// on exactly one side. In floats: within rounding of the exact values.
fn ends(
    body: &Brep,
    walls: &[FaceId],
    c: &scx_surface::Cylinder,
    opened: &BTreeSet<FaceId>,
    w: f64,
) -> Option<(f64, f64)> {
    let a = c.frame().origin().to_vec();
    let z = c.frame().z().as_vec();
    let (mut top, mut bottom) = (None, None);
    for g in body.faces().filter(|g| !walls.contains(&g.id())) {
        let Surface::Plane(pl) = g.surface() else {
            return None;
        };
        let solid = |side| g.shell(side).region().is_solid();
        let up = pl.frame().z().as_vec();
        // the outward normal: away from the material
        let n = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => up,
            (true, false) => -up,
            _ => return None,
        };
        // the plane's place along the axis, and whether it is moved
        let at = z.dot(pl.frame().origin().to_vec() - a);
        let moved = !opened.contains(&g.id());
        let slot = if n.dot(z) > 0.0 {
            &mut top
        } else {
            &mut bottom
        };
        if slot.replace((at, moved)).is_some() {
            return None;
        }
    }
    let ((hi, m_hi), (lo, m_lo)) = (top?, bottom?);
    let height = hi - lo;
    let moved = f64::from(u8::from(m_hi) + u8::from(m_lo));
    let meet = if moved == 0.0 {
        f64::INFINITY
    } else {
        height / moved
    };
    Some((height - moved * w, meet))
}

/// The length of the rod's axis (the axis of `c`, the cylinder of the rod's wall `wall`) left
/// inside every plane face's half-space moved into the material by the wall `|t|`, an open face
/// not moved (the cavity runs out through it): the sharp cavity's length along the axis, which
/// bounds the rounded one's. Negative where the moved planes miss each other on the axis (a disc
/// whose end walls meet), `None` where a plane face is not solid on exactly one side. Read on the
/// axis itself: the cavity lies within `r - |t|` (at most the intersection tolerance) of it, so
/// a slanted end moves the length by at most that times its slope; and in floats, so the length
/// is within rounding of the exact one. Used only to decide whether a cavity stays along the
/// axis where its moved ends cross inside its cylinder ([`cavity_gone`]'s band, shell-review-3 F1),
/// not as a certificate.
fn axial_length(
    body: &Brep,
    walls: &[FaceId],
    c: &scx_surface::Cylinder,
    opened: &BTreeSet<FaceId>,
    t: f64,
) -> Option<f64> {
    let a = c.frame().origin().to_vec();
    let z = c.frame().z().as_vec();
    let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
    for g in body.faces().filter(|g| !walls.contains(&g.id())) {
        let Surface::Plane(pl) = g.surface() else {
            return None;
        };
        let solid = |side| g.shell(side).region().is_solid();
        let up = pl.frame().z().as_vec();
        // the outward normal: away from the material
        let n = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => up,
            (true, false) => -up,
            _ => return None,
        };
        let moved = if opened.contains(&g.id()) {
            0.0
        } else {
            t.abs()
        };
        // a point `a + s z` of the axis is inside: `n . (a + s z - o) <= -moved`
        let room = -moved - n.dot(a - pl.frame().origin().to_vec());
        let along = n.dot(z);
        if along > 0.0 {
            hi = hi.min(room / along);
        } else if along < 0.0 {
            lo = lo.max(room / along);
        } else if room < 0.0 {
            return Some(f64::NEG_INFINITY);
        }
    }
    Some(hi - lo)
}

/// Whether the rod's moved end planes miss each other on its axis by the zone or more
/// ([`axial_length`] at most `-zone`): its ends cross, a limiting dimension past the meeting's
/// band whatever its radius leaves (zzJN Q2).
fn crossed(
    body: &Brep,
    walls: &[FaceId],
    c: &scx_surface::Cylinder,
    opened: &BTreeSet<FaceId>,
    t: f64,
    zone: f64,
) -> bool {
    axial_length(body, walls, c, opened, t).is_some_and(|len| len <= -zone)
}

/// What [`cavity_gone`] found of a rod's or a ball's cavity.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum RodCavity {
    /// Its diameter is under the zone: thinner than the resolution, gone (row PF3289), the
    /// rod's wall named.
    Gone(FaceId),
    /// Gone as where the offset finds the walls meeting, the solid region named where no face
    /// is open (rows PF3129, PF3418): a rod with square ends whose end walls just meet (the
    /// cavity a disc thinner than the zone), a band cavity whose rims stand under the zone
    /// apart along every generator (PF3398, the slanted counterpart), or a ball's cavity under
    /// the zone across (PF3417).
    Flat,
    /// Refused naming the room ([`room`]) of the wall `at` which a rod's cavity vanishes (mm):
    /// a cavity from the zone to two zones across, which stays but is not built (`at` the
    /// radius, or the end walls' meeting where that comes first), or no cavity at all (a wall
    /// past the radius or past where the end walls meet, PF3415, PF3418). `face` is the face
    /// whose collapse sets `at` (the rod's wall), `None` where the end walls' meeting does, as
    /// for a convex body of planes. Never a ball's (shell-review-1).
    Room {
        /// The face whose collapse sets `at`.
        face: Option<FaceId>,
        /// The wall at which the cavity vanishes (mm).
        at: f64,
    },
    /// A rod's cavity from the zone to two zones across, which stays (row PF3398): written in
    /// closed form where [`band`] can, else refused as [`RodCavity::Room`] of the rod's wall
    /// `face` and `at`.
    Band {
        /// The rod's wall.
        face: FaceId,
        /// The wall at which the cavity vanishes (mm).
        at: f64,
    },
}

/// `body` returned as it was, its shell's cavity gone as thinner than the resolution (rows
/// `PF3129`, `PF3289`): each face of `opened` named by a [`WarningKind::PickNotHonoured`]
/// warning for `why`, or, with no face open, `closed` named by a [`WarningKind::CavityGone`].
fn cavity_left_out(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    closed: Entity,
    why: NotHonoured,
) -> Done<Shelled> {
    let mut report = Report::empty(0);
    report.warnings = if opened.is_empty() {
        vec![Warning {
            entity: closed,
            kind: WarningKind::CavityGone,
        }]
    } else {
        opened
            .iter()
            .map(|&f| Warning {
                entity: Entity::Face(f),
                kind: WarningKind::PickNotHonoured { why },
            })
            .collect()
    };
    Done::new(body.clone(), Changes::default(), report)
}

/// Whether the cylinder face `face` (on `c`) holds its material inside the cylinder: its
/// solid side is the one the cylinder's normal points away from, where that normal points
/// away from the axis, or the other way round.
fn holds_inside(face: scx_brep::Face<'_>, c: &scx_surface::Cylinder) -> bool {
    held(face, c) == Some(true)
}

/// Which side of the cylinder `c` the face `face` on it holds its material on: `Some(true)`
/// inside ([`holds_inside`]), `Some(false)` outside (a bore's wall), `None` where it is solid
/// on both sides or neither.
fn held(face: scx_brep::Face<'_>, c: &scx_surface::Cylinder) -> Option<bool> {
    let uv = Point2::new(0.0, 0.0);
    let p = c.point(uv);
    let z = c.frame().z().as_vec();
    let d = p - c.frame().origin();
    let radial = d - z * d.dot(z);
    let out = c.normal(uv).as_vec().dot(radial) > 0.0;
    let solid = |side| face.shell(side).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => Some(out),
        (true, false) => Some(!out),
        _ => None,
    }
}

/// Where a copied face's sides go: the shell for its old void side and for its old solid
/// side.
#[derive(Debug, Clone, Copy)]
struct Turn {
    void: ShellId,
    solid: ShellId,
}

/// The two shells the lining's sides go to: the body's own when the cavity reaches the
/// outside through an open face; a new shell of the solid and a new void region's shell
/// when it is closed. Returns (material side, cavity side).
fn lining(draft: &mut Draft, pair: Pair, closed: bool) -> Result<(ShellId, ShellId), OffsetError> {
    if !closed {
        return Ok((pair.solid, pair.void));
    }
    let table = |e| OffsetError::Defect(OffsetDefect::Table(e));
    let material = draft
        .add_shell(ShellRecord::new(pair.region))
        .map_err(table)?;
    let void = draft.add_region(false).map_err(table)?;
    let cavity = draft.add_shell(ShellRecord::new(void)).map_err(table)?;
    Ok((material, cavity))
}

/// The inward shell: `cavity` copied in, turned to face the material, and each open face
/// given the cavity's loop on it as a hole, or cut to its band. Returns the copies' ids.
fn inward(
    draft: &mut Draft,
    body: &Brep,
    (cavity, said): (&Brep, &Changes),
    rims: &Rims,
    pair: Pair,
) -> Result<Copied, OffsetError> {
    let (material, hollow) = lining(draft, pair, rims.is_empty())?;
    // The cavity's old void side faces the wall's material now; its solid side the hollow.
    let turn = Turn {
        void: material,
        solid: hollow,
    };
    let faces: Vec<FaceId> = cavity
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !rims.contains_key(f))
        .collect();
    // The edges of an opening that goes whole are the body's own, but for those round a ring of it.
    let mut shared: BTreeSet<EdgeId> = BTreeSet::new();
    for (&o, rim) in rims {
        let (Rim::Whole(rings), Some(own)) = (rim, body.face(o)) else {
            continue;
        };
        let ringed: BTreeSet<usize> = rings.iter().map(|r| r.own).collect();
        let goes = (own.record().loops.iter().enumerate()).filter(|(i, _)| !ringed.contains(i));
        shared.extend(goes.flat_map(|(_, l)| &l.uses).map(|u| u.edge));
    }
    let Copied { edges, faces } = copy_in(draft, body, cavity, &faces, &[], &shared, turn, said)?;
    for (&o, rim) in rims {
        if matches!(rim, Rim::Whole(_)) {
            continue;
        }
        let (Some(rim_face), Some(top)) = (body.face(o), cavity.face(o)) else {
            continue;
        };
        if let Rim::Band(band) = rim {
            let own = |e: EdgeId| Some(e);
            let copied = |e: EdgeId| edges.get(&e).copied();
            write_band(draft, o, band, (body, &own), (cavity, &copied), band.outer)?;
            continue;
        }
        if rim_face.surface() != top.surface() || top.record().loops.len() != 1 {
            return Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                ShellWhy::RimSplits { face: o },
            )));
        }
        let hole = top
            .record()
            .loops
            .first()
            .map(|l| reversed(&remapped(l, &edges)))
            .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?;
        add_fins(draft, o, &hole);
        let rec = draft
            .face_mut(o)
            .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?;
        rec.loops.push(hole);
    }
    Ok(Copied { edges, faces })
}

/// Cuts the open face `o` down to its `rings`, each between a loop of its own and the cavity's, whose
/// edges' copies are `edges`. The first keeps the face's id and the others are pieces of it; with none
/// the face goes. Returns their ids.
///
/// `pays` is asked before each step: for the face's own loops and the fins of their edges, and for each
/// ring its two loops, read and written. An error of its leaves the draft half written.
fn write_rings(
    draft: &mut Draft,
    o: FaceId,
    rings: &[Ring],
    (body, cavity): (&Brep, &Brep),
    edges: &BTreeMap<EdgeId, EdgeId>,
    pays: &mut impl FnMut(usize) -> Result<(), OffsetError>,
) -> Result<Vec<FaceId>, OffsetError> {
    if rings.is_empty() {
        draft.remove_face(o);
        return Ok(Vec::new());
    }
    let bad = || OffsetError::Defect(OffsetDefect::Geometry);
    let (own, top) = body.face(o).zip(cavity.face(o)).ok_or_else(bad)?;
    let (own, top) = (own.record(), top.record());
    for l in &own.loops {
        // the loop, and its copy where the record is first written
        pays(1 + 2 * l.uses.len())?;
        for u in &l.uses {
            pays(body.edge(u.edge).map_or(0, |e| e.fins().len()))?;
            if let Some(adj) = draft.adjacency_mut(u.edge) {
                adj.fins.retain(|f| f.face != o);
            }
        }
    }
    let mut made = Vec::with_capacity(rings.len());
    for r in rings {
        let (a, b) = (own.loops.get(r.own))
            .zip(top.loops.get(r.cavity))
            .ok_or_else(bad)?;
        pays(1 + 3 * (a.uses.len() + b.uses.len()))?;
        let (a, b) = (a.clone(), reversed(&remapped(b, edges)));
        // A face's outer loop comes first: round a hole it is the cavity's.
        let loops = if r.own == 0 { vec![a, b] } else { vec![b, a] };
        if made.is_empty() {
            for l in &loops {
                add_fins(draft, o, l);
            }
            draft.face_mut(o).ok_or_else(bad)?.loops = loops;
            made.push(o);
            continue;
        }
        // of the two loops alone: the face's others are not copied for each ring
        let mut rec = FaceRecord::new(own.surface.clone(), own.sides, loops);
        rec.made_over.clone_from(&own.made_over);
        let n = draft
            .add_face(rec)
            .map_err(|e| OffsetError::Defect(OffsetDefect::Table(e)))?;
        draft
            .derive(n, Origin::Face(o))
            .map_err(|e| OffsetError::Defect(OffsetDefect::Lineage(e)))?;
        made.push(n);
    }
    Ok(made)
}

/// An edge map into the draft: the body's own edges map to themselves, a copied body's to
/// their copies.
type Ids<'m> = &'m dyn Fn(EdgeId) -> Option<EdgeId>;

/// Writes `band` into the open face `o`: its loop is the outer cap's, the pole's use replaced
/// by the inner circle's run backwards and the seam's uses narrowed to the band; the face's
/// seam (the body's, `own.seam`) takes the outer seam's curve over the band and ends at the
/// two circles' vertices; the body's pole edge and vertex go. `outer` and `inner` are each a
/// body and its edges' ids in the draft; `own` is the body's own cap of `o`.
fn write_band(
    draft: &mut Draft,
    o: FaceId,
    band: &Band,
    outer: (&Brep, Ids<'_>),
    inner: (&Brep, Ids<'_>),
    own: Cap,
) -> Result<(), OffsetError> {
    let bad = || OffsetError::Defect(OffsetDefect::Geometry);
    let a_loop = outer
        .0
        .face(o)
        .and_then(|f| f.record().loops.first().cloned())
        .ok_or_else(bad)?;
    let b_circle = inner
        .0
        .face(o)
        .and_then(|f| {
            f.record()
                .loops
                .first()?
                .uses
                .get(band.inner.circle)
                .cloned()
        })
        .ok_or_else(bad)?;
    let mapped = |u: &EdgeUse, ids: Ids<'_>| -> Result<EdgeUse, OffsetError> {
        let mut c = EdgeUse::new(ids(u.edge).ok_or_else(bad)?, u.sense, u.geom.clone());
        c.bound.clone_from(&u.bound);
        Ok(c)
    };
    let mut uses = Vec::with_capacity(4);
    for (k, u) in a_loop.uses.iter().enumerate() {
        uses.push(if k == band.outer.pole {
            let c = mapped(&b_circle, inner.1)?;
            let mut r = EdgeUse::new(c.edge, c.sense.reversed(), c.geom);
            r.bound = c.bound;
            r
        } else if u.edge == band.outer.seam {
            let geom = match &u.geom {
                UseGeom::Pcurve { curve, .. } => UseGeom::Pcurve {
                    curve: curve.clone(),
                    interval: band.interval,
                },
                UseGeom::Point(_) => return Err(bad()),
            };
            let mut c = EdgeUse::new(own.seam, u.sense, geom);
            c.bound.clone_from(&u.bound);
            c
        } else {
            mapped(u, outer.1)?
        });
    }
    let r = LoopRecord::new(uses);
    // The seam's new geometry: the outer seam's curve over the band, between the circles.
    let seam = outer.0.edge(band.outer.seam).ok_or_else(bad)?;
    let circle_of = |l: &LoopRecord, k: usize| l.uses.get(k).map(|u| u.edge);
    let a_circle = circle_of(&a_loop, band.outer.circle)
        .and_then(outer.1)
        .and_then(|e| draft.edge(e))
        .map(|e| e.ends()[0])
        .ok_or_else(bad)?;
    let b_vertex = inner.1(b_circle.edge)
        .and_then(|e| draft.edge(e))
        .map(|e| e.ends()[0])
        .ok_or_else(bad)?;
    let EdgeShape::Curve { curve, .. } = seam.shape() else {
        return Err(bad());
    };
    let shape = EdgeShape::Curve {
        curve: curve.clone(),
        interval: band.interval,
    };
    let ends = if band.inner_first {
        [b_vertex, a_circle]
    } else {
        [a_circle, b_vertex]
    };
    let accuracy = seam.geometry().accuracy.clone();
    // The face's old fins go; the body's pole edge and vertex with them.
    let old: Vec<LoopRecord> = draft
        .face(o)
        .map(|f| f.record().loops.clone())
        .ok_or_else(bad)?;
    let pole = old
        .first()
        .and_then(|l| l.uses.get(own.pole))
        .map(|u| u.edge)
        .ok_or_else(bad)?;
    for u in old.iter().flat_map(|l| &l.uses) {
        if let Some(adj) = draft.adjacency_mut(u.edge) {
            adj.fins.retain(|f| f.face != o);
        }
    }
    let pole_vertex = draft.edge(pole).map(|e| e.ends()[0]).ok_or_else(bad)?;
    draft.remove_edge(pole);
    draft.remove_vertex(pole_vertex);
    let geom = draft.edge_mut(own.seam).ok_or_else(bad)?;
    geom.shape = shape;
    geom.ends = ends;
    scx_brep::op::rewrite(&mut geom.accuracy, accuracy);
    add_fins(draft, o, &r);
    draft.face_mut(o).ok_or_else(bad)?.loops = vec![r];
    Ok(())
}

/// The outward shell: `grown` copied in as the outside, the body's faces turned round to
/// line the cavity, and each open face given the grown face's loop as its outer loop and its
/// own loop, reversed, as the hole, or cut to its band. Returns the copies' ids.
fn outward(
    draft: &mut Draft,
    body: &Brep,
    (grown, said): (&Brep, &Changes),
    rims: &Rims,
    pair: Pair,
) -> Result<Copied, OffsetError> {
    let (material, hollow) = lining(draft, pair, rims.is_empty())?;
    for face in body.faces() {
        if rims.contains_key(&face.id()) {
            continue;
        }
        let rec = draft
            .face_mut(face.id())
            .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?;
        for side in &mut rec.sides {
            *side = if *side == pair.void { material } else { hollow };
        }
    }
    let turn = Turn {
        void: pair.void,
        solid: pair.solid,
    };
    let faces: Vec<FaceId> = grown
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !rims.contains_key(f))
        .collect();
    let holes: Vec<FaceId> = rims
        .iter()
        .filter(|(_, r)| matches!(r, Rim::Hole))
        .map(|(&o, _)| o)
        .collect();
    let Copied { edges, faces } = copy_in(
        draft,
        body,
        grown,
        &faces,
        &holes,
        &BTreeSet::new(),
        turn,
        said,
    )?;
    for (&o, rim) in rims {
        let (Some(own), Some(top)) = (body.face(o), grown.face(o)) else {
            continue;
        };
        if let Rim::Band(band) = rim {
            let copied = |e: EdgeId| edges.get(&e).copied();
            let own_ids = |e: EdgeId| Some(e);
            write_band(
                draft,
                o,
                band,
                (grown, &copied),
                (body, &own_ids),
                band.inner,
            )?;
            continue;
        }
        if own.surface() != top.surface()
            || own.record().loops.len() != 1
            || top.record().loops.len() != 1
        {
            return Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                ShellWhy::RimSplits { face: o },
            )));
        }
        let (Some(outer), Some(inner)) = (top.record().loops.first(), own.record().loops.first())
        else {
            continue;
        };
        let outer = remapped(outer, &edges);
        let hole = reversed(inner);
        // The old loop's fins turn with it; the outer loop's edges are new.
        for u in &inner.uses {
            if let Some(adj) = draft.adjacency_mut(u.edge) {
                for fin in &mut adj.fins {
                    if fin.face == o {
                        fin.sense = fin.sense.reversed();
                    }
                }
            }
        }
        add_fins(draft, o, &outer);
        let rec = draft
            .face_mut(o)
            .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?;
        rec.loops = vec![outer, hole];
    }
    Ok(Copied { edges, faces })
}

/// Copies `faces` of `from` (an offset of `body`, its topology kept) into `draft` with their
/// edges and vertices, and the edges of `rims`' loops, each side sent by `turn`, each record
/// named for the entity of `body` it is an offset of, by the offset's changes `said`. An edge of `shared` is one of the body's
/// that `from` left as it was: it and its vertices are used, not copied. Returns the copies' ids.
fn copy_in(
    draft: &mut Draft,
    body: &Brep,
    from: &Brep,
    faces: &[FaceId],
    rims: &[FaceId],
    shared: &BTreeSet<EdgeId>,
    turn: Turn,
    said: &Changes,
) -> Result<Copied, OffsetError> {
    // The result answers for what either body left out; the offset's list starts with the
    // body's own, which the draft has.
    let known = body.removed().len();
    for r in from.removed().iter().skip(known) {
        draft.note_removed(*r);
    }
    let table = |e| OffsetError::Defect(OffsetDefect::Table(e));
    // An entity the offset made is named for what it came from (a step's face for its edge), as
    // after the Boolean ([`own_lineage`]).
    let derive = |draft: &mut Draft, n: Entity, x: Entity| -> Result<(), OffsetError> {
        for o in offset_origins(said, x) {
            let known = match o {
                Origin::Offset(Entity::Face(f)) => body.face(f).is_some(),
                Origin::Offset(Entity::Edge(e)) => body.edge(e).is_some(),
                Origin::Offset(Entity::Vertex(v)) => body.vertex(v).is_some(),
                _ => false,
            };
            if known {
                let to = |e| OffsetError::Defect(OffsetDefect::Lineage(e));
                match n {
                    Entity::Face(n) => draft.derive(n, o).map_err(to)?,
                    Entity::Edge(n) => draft.derive(n, o).map_err(to)?,
                    Entity::Vertex(n) => draft.derive(n, o).map_err(to)?,
                    Entity::Region(_) | Entity::Shell(_) => {}
                }
            }
        }
        Ok(())
    };
    let mut wanted: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in faces.iter().chain(rims) {
        if let Some(face) = from.face(f) {
            wanted.extend(face.uses().map(|u| u.edge().id()));
        }
    }
    let mut vertices: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    let mut edges: BTreeMap<EdgeId, EdgeId> = shared.iter().map(|&e| (e, e)).collect();
    vertices.extend(
        shared
            .iter()
            .filter_map(|&e| body.edge(e))
            .flat_map(|e| e.ends().map(|v| (v, v))),
    );
    for &e in &wanted {
        if shared.contains(&e) {
            continue;
        }
        let Some(edge) = from.edge(e) else { continue };
        let mut ends = edge.ends();
        for v in &mut ends {
            if let Some(&n) = vertices.get(v) {
                *v = n;
                continue;
            }
            let rec = from
                .vertex(*v)
                .map(|x| x.record().clone())
                .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?;
            let n = draft.add_vertex(rec).map_err(table)?;
            derive(draft, n.into(), Entity::Vertex(*v))?;
            vertices.insert(*v, n);
            *v = n;
        }
        let geom = edge.geometry();
        let mut copy = EdgeGeom::new(geom.shape.clone(), ends);
        copy.accuracy.clone_from(&geom.accuracy);
        let n = draft.add_edge(copy).map_err(table)?;
        derive(draft, n.into(), Entity::Edge(e))?;
        edges.insert(e, n);
    }
    let solid = |s: ShellId| from.shell(s).is_some_and(|s| s.region().is_solid());
    let mut copies: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for &f in faces {
        let Some(face) = from.face(f) else { continue };
        let rec = face.record();
        let side = |s: ShellId| if solid(s) { turn.solid } else { turn.void };
        let sides = [side(rec.sides[0]), side(rec.sides[1])];
        let loops = rec.loops.iter().map(|l| remapped(l, &edges)).collect();
        let n = draft
            .add_face(FaceRecord::new(rec.surface.clone(), sides, loops))
            .map_err(table)?;
        derive(draft, n.into(), Entity::Face(f))?;
        copies.insert(f, n);
    }
    Ok(Copied {
        edges,
        faces: copies,
    })
}

/// What [`copy_in`] copied: each edge and face of the copied body, by its id there, with its
/// copy's id in the draft.
struct Copied {
    edges: BTreeMap<EdgeId, EdgeId>,
    faces: BTreeMap<FaceId, FaceId>,
}

/// The faces of `made` copied from `from` ([`Copied`]) that are faces of the body the
/// offset's gate passed whole (`passed`, of `from`'s ids) by identity, so that no two of them
/// pass through each other (row `PF2337`, ruled 12-08): the same surface object (an analytic
/// surface the same value, a net the same allocation), the same loops (each use's edge the
/// copy of the gated face's edge, its sense, pcurve and interval the same) and the same trim
/// edges (curve, accuracy and end vertices the same). The gate asked every pair of the gated
/// body's faces within the coincidence reach at its size, or decided it by construction; a
/// pair of such copies is the same two point sets with the same shared edges and corners, in a
/// body at least as large (checked: a shell holds its cavity), whose reach is no smaller, so
/// it holds no crossing the shell's gate could find. Nothing here reads a distance or a
/// tolerance: any face a step after the gate touched (`read_nets::back`, a rim, a cap) is
/// left out and stays asked.
fn unchanged(made: &Brep, from: &Brep, passed: &Passed, copies: &Copied) -> BTreeSet<FaceId> {
    let gated = match passed {
        Passed::Result => from,
        Passed::Before(b) => b,
    };
    let size = |b: &Brep| {
        b.bounding_box().map(|e| {
            [e.min(), e.max()]
                .iter()
                .flat_map(|p| [p.x, p.y, p.z])
                .fold(0.0, |m: f64, x| m.max(x.abs()))
        })
    };
    // The coincidence reach grows with the body's largest coordinate (`scx_check`'s `pair`).
    match (size(gated), size(made)) {
        (Some(g), Some(m)) if g <= m => {}
        _ => return BTreeSet::new(),
    }
    let same_vertex = |g: VertexId, m: VertexId| match (gated.vertex(g), made.vertex(m)) {
        (Some(g), Some(m)) => g.record() == m.record(),
        _ => false,
    };
    let same_edge = |g: EdgeId, m: EdgeId| {
        if copies.edges.get(&g) != Some(&m) {
            return false;
        }
        let (Some(ge), Some(me)) = (gated.edge(g), made.edge(m)) else {
            return false;
        };
        let (gg, mg) = (ge.geometry(), me.geometry());
        gg.shape == mg.shape
            && gg.accuracy == mg.accuracy
            && gg
                .ends
                .iter()
                .zip(&mg.ends)
                .all(|(&a, &b)| same_vertex(a, b))
    };
    let same_loop = |g: &LoopRecord, m: &LoopRecord| {
        g.uses.len() == m.uses.len()
            && g.uses.iter().zip(&m.uses).all(|(a, b)| {
                a.sense == b.sense
                    && a.geom == b.geom
                    && a.bound == b.bound
                    && same_edge(a.edge, b.edge)
            })
    };
    copies
        .faces
        .iter()
        .filter(|&(&g, &m)| {
            let (Some(gf), Some(mf)) = (gated.face(g), made.face(m)) else {
                return false;
            };
            let (gr, mr) = (gf.record(), mf.record());
            same_surface(&gr.surface, &mr.surface)
                && gr.loops.len() == mr.loops.len()
                && gr.loops.iter().zip(&mr.loops).all(|(a, b)| same_loop(a, b))
        })
        .map(|(_, &m)| m)
        .collect()
}

/// Whether `a` and `b` are the same surface object: an analytic surface the same value, a
/// net or definition the same allocation.
fn same_surface(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Nurbs(x), Surface::Nurbs(y)) => Arc::ptr_eq(x, y),
        (Surface::Procedural(x), Surface::Procedural(y)) => Arc::ptr_eq(x, y),
        (Surface::Nurbs(_) | Surface::Procedural(_), _)
        | (_, Surface::Nurbs(_) | Surface::Procedural(_)) => false,
        _ => a == b,
    }
}

/// `l` with its edges sent by `edges` (an edge not in it kept).
fn remapped(l: &LoopRecord, edges: &BTreeMap<EdgeId, EdgeId>) -> LoopRecord {
    LoopRecord::new(
        l.uses
            .iter()
            .map(|u| {
                let mut c = EdgeUse::new(
                    edges.get(&u.edge).copied().unwrap_or(u.edge),
                    u.sense,
                    u.geom.clone(),
                );
                c.bound.clone_from(&u.bound);
                c
            })
            .collect(),
    )
}

/// `l` run the other way: its uses in reverse order, each sense turned. A use's pcurve and
/// interval are kept, since a reversed use runs its pcurve from the interval's end.
fn reversed(l: &LoopRecord) -> LoopRecord {
    LoopRecord::new(
        l.uses
            .iter()
            .rev()
            .map(|u| {
                let mut c = EdgeUse::new(u.edge, u.sense.reversed(), u.geom.clone());
                c.bound.clone_from(&u.bound);
                c
            })
            .collect(),
    )
}

/// A fin of face `f` on each edge of `l`, for a loop written into a face that is already
/// in the draft.
fn add_fins(draft: &mut Draft, f: FaceId, l: &LoopRecord) {
    for u in &l.uses {
        if let Some(adj) = draft.adjacency_mut(u.edge) {
            adj.fins.push(Fin::new(f, u.sense));
        }
    }
}

/// Every face of solid `body` moved by `distance` away from its material, joined by `join`,
/// its wrapping faces' seams turned clear of their loops first and back after where the
/// offset kept the face (research 80 `SE1b`).
fn solid_outset(
    body: &Brep,
    distance: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    match crate::seams::clear(body, cx) {
        None => {
            let asks: Vec<(FaceId, Length)> = body.faces().map(|f| (f.id(), distance)).collect();
            let done = offset_body_by(body, &asks, join, cx)?;
            crate::apex::capped(body, &asks, join, done, cx)
        }
        Some(cleared) => {
            let asks: Vec<(FaceId, Length)> =
                cleared.body.faces().map(|f| (f.id(), distance)).collect();
            let done = offset_body_by(&cleared.body, &asks, join, cx)?;
            let done = crate::apex::capped(&cleared.body, &asks, join, done, cx)?;
            Ok(crate::seams::back(cleared, done, cx))
        }
    }
}

/// Every face of `body` moved by `distance`: for a solid, away from the material on every
/// face ([`offset_faces`](crate::offset_faces) of all of them, joined by `join`); for a sheet of one plane face,
/// along its natural normal, its edges and vertices with it. (Not [`offset_sheets`](crate::offset_sheets),
/// which copies a body's faces out as a stitched sheet.)
///
/// # Errors
///
/// As [`offset_faces`](crate::offset_faces) for a solid; for a sheet, [`OffsetError::Thickness`] for a distance
/// not finite, [`OffsetUnsupported::Sheet`] ([`SheetWhy`](crate::SheetWhy)) for a sheet of several faces or a face not on a
/// plane, [`OffsetError::Defect`].
pub fn offset_sheet(
    body: &Brep,
    distance: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let before = cx.scratch.charged();
    let done = sheet_moved(body, distance, join, cx)?;
    note_said(&done, before, cx);
    Ok(done)
}

/// [`offset_sheet`], not all it says of its work noted in the scratch.
fn sheet_moved(
    body: &Brep,
    distance: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let paired = pair(body);
    let mark = cx.scratch.owed_mark();
    cx.rest_on_poles(body);
    // Round holes and corners whose rim tubes pinch at their axes first (the pin's
    // `offset_with_pinched_rims`, rows PF4659 and PF4749), on a solid of any number of shells
    // as there: a blocked hole or corner is refused before the shells are counted.
    if join == Join::Round
        && matches!(
            paired,
            Ok(_)
                | Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                    ShellWhy::Shells
                )))
        )
    {
        let mut plain = |b: &Brep, cx: &mut Cx<'_>| solid_outset(b, distance, join, cx);
        match crate::pinch::with_pinched_rims(body, distance, &mut plain, cx)? {
            Pinched::Built(done) => {
                let mut done = *done;
                done.settle(cx.scratch, mark);
                return Ok(done);
            }
            // The pin's own fallback to the join (`offset_with_pinched_rims`' `or_none`;
            // RD97), recorded on a result the join builds.
            Pinched::FellBack => cx.scratch.owe(Owed::PinRetry, None),
            Pinched::No => {}
        }
    }
    match paired {
        Ok(_) => {
            // The join's retries (RD54) recorded on the result.
            solid_outset(body, distance, join, cx).map(|mut done| {
                done.settle(cx.scratch, mark);
                done
            })
        }
        Err(OffsetError::NotSolid) => {
            let d = distance.mm();
            if !d.is_finite() {
                return Err(OffsetError::Thickness { value: d });
            }
            if body.resolution() != cx.doc.resolution() {
                return Err(OffsetError::OtherDocument);
            }
            let face = crate::thicken::one_plane(body)?;
            let n = face.1;
            let mut draft = body.edit();
            draft
                .transform(&scx_num::math::Affine::translation(n * d), cx.doc)
                .map_err(|e| OffsetError::Defect(OffsetDefect::Transform(e)))?;
            let (made, changes) = draft
                .finish(cx.doc)
                .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
            Ok(Done::new(made, changes, Report::empty(0)))
        }
        Err(e) => Err(e),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Frame;

    /// A block with a ledge 2 high beside it, open over the ledge at a wall of 2: the cavity's floor is level with the ledge and runs on into it.
    /// A face with a point of the floor inside it is not shown to be the outside, whatever its id; what is left of the open side is.
    #[test]
    fn a_floor_level_with_a_ledge_is_not_taken_for_the_outside() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mut block = |x: f64, size: [f64; 3]| {
            let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, size.map(Length::from_mm), cx)
                .unwrap()
                .body
        };
        let [high, ledge] = [
            block(0.0, [30.0, 20.0, 12.0]),
            block(30.0, [5.0, 20.0, 2.0]),
        ];
        let body = boolean(&high, &ledge, BooleanOp::Union, cx).unwrap().body;
        let has = |b: &Brep, p: [f64; 3]| -> Vec<FaceId> {
            let p = Point3::new(p[0], p[1], p[2]);
            let inside = |f: &FaceId| {
                let n = &mut Budget::unlimited();
                scx_bodyq::face_interior(b, *f, p, n, &Stop::new()).unwrap()
            };
            b.faces().map(scx_brep::Face::id).filter(inside).collect()
        };
        let open = has(&body, [30.0, 10.0, 6.0]);
        assert_eq!(open.len(), 1);
        let made = shell(&body, &open, Length::from_mm(-2.0), Join::Extend, cx)
            .unwrap()
            .body;
        let sides = by_surface(&body, body.faces(), &mut Budget::unlimited(), cx).unwrap();
        for (at, outside) in [
            ([10.0, 10.0, 2.0], false),
            ([2.0, 10.0, 6.0], false),
            ([30.0, 1.0, 6.0], true),
            ([10.0, 10.0, 12.0], true),
            ([10.0, 10.0, 0.0], true),
        ] {
            let faces = has(&made, at);
            assert_eq!(faces.len(), 1, "{at:?}");
            let face = made.face(faces[0]).unwrap();
            let shown = on_outside(&body, &sides, &made, face, &mut Budget::unlimited(), cx);
            assert_eq!(shown.unwrap(), outside, "{at:?}");
        }
    }

    /// A block of `n` posts on a plate and the plate's shell with nothing open, 2 thick.
    fn posts(n: u32, cx: &mut Cx<'_>) -> (Brep, Brep) {
        let mut block = |x: f64, y: f64, z: f64, size: [f64; 3]| {
            let at = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, size.map(Length::from_mm), cx)
                .unwrap()
                .body
        };
        let mut body = block(0.0, 0.0, 0.0, [3.0 * f64::from(n) + 1.0, 20.0, 12.0]);
        let posts: Vec<Brep> = (0..n)
            .map(|k| block(3.0 * f64::from(k) + 1.0, 9.0, 12.0, [2.0, 2.0, 1.0]))
            .collect();
        for post in &posts {
            body = boolean(&body, post, BooleanOp::Union, cx).unwrap().body;
        }
        let made = shell(&body, &[], Length::from_mm(-2.0), Join::Extend, cx)
            .unwrap()
            .body;
        (body, made)
    }

    /// The look for the walls of the cavity is paid by what it goes over: the body's faces are put together by surface
    /// once, not for each face of the shell. A grant that ends on the way is no answer, also one unit short.
    #[test]
    fn the_walls_of_a_cavity_are_looked_for_once_and_paid() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut paid = Vec::new();
        for n in [4, 16] {
            let cx = &mut plain.cx(&doc);
            let (body, made) = posts(n, cx);
            let read = |limit: u64| {
                let budget = &mut Budget::new(limit);
                let walls = cavity_walls(&body, body.faces(), &made, made.faces(), budget, cx);
                (walls, budget.used())
            };
            let (all, whole) = read(u64::MAX);
            let all = all.unwrap();
            assert_eq!(all.len(), made.faces().len() - body.faces().len());
            paid.push(whole);
            // the looks at a surface alone: every face against every surface before it
            assert!(whole > (made.faces().len() + body.faces().len()) as u64);
            for limit in (0..64).map(|k| whole * k / 64).chain([whole - 1]) {
                let (walls, _) = read(limit);
                assert!(matches!(walls, Err(OffsetError::Exhausted)), "{n}, {limit}");
            }
            let (walls, used) = read(whole);
            assert_eq!((walls.unwrap(), used), (all, whole), "{n}");
        }
        // four times the posts: with the faces of a surface sought anew for each face, and each edge against every
        // other, it would be the cube
        assert!(paid[1] < 20 * paid[0], "{paid:?}");
    }

    /// A stop while the body's faces are put together, and one while the shell's are looked at, ends the look there.
    #[test]
    fn a_stop_in_the_middle_of_the_look_for_walls_is_heard() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let (body, made) = posts(4, &mut plain.cx(&doc));
        for (first, at) in [(true, 0), (true, 9), (false, 0), (false, 9)] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut asked = [0, 0];
            let [own, faces] = &mut asked;
            let walls = cavity_walls(
                &body,
                body.faces().inspect(|_| {
                    if first && *own == at {
                        stop.set();
                    }
                    *own += 1;
                }),
                &made,
                made.faces().inspect(|_| {
                    if !first && *faces == at {
                        stop.set();
                    }
                    *faces += 1;
                }),
                &mut Budget::unlimited(),
                &cx,
            );
            assert!(matches!(walls, Err(OffsetError::Stopped)), "{first} {at}");
            assert_eq!(asked[usize::from(!first)], at + 1, "{first} {at}");
        }
    }

    /// The bound behind a face is given for all it takes and for no less: a look cut short anywhere, in the search for the walls or in the
    /// measuring after it, is a spent budget, though a bound may have been reached by then.
    #[test]
    fn a_bound_from_a_look_cut_short_is_not_given() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let (body, made) = posts(2, &mut plain.cx(&doc));
        let under = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z == 0.0);
        let pick = body.faces().find(under).unwrap().id();
        let look = |limit: u64| {
            let mut p = PlainCx::with_budget(limit);
            let done = Done::new(made.clone(), Changes::default(), Report::empty(7));
            let said = on_balance(done, &mut p.cx(&doc), |done, budget, cx| {
                said_behind(&body, &[pick], -3.0, done, budget, cx)
            });
            let left = p.cx(&doc);
            (said, left.scratch.overruns(), left.scratch.unreported())
        };
        let (said, ..) = look(u64::MAX);
        let Report { work: whole, .. } = said.unwrap().0.report;
        let (said, overruns, lost) = look(whole);
        let (done, proved) = said.unwrap();
        assert!(proved);
        let Report { work, .. } = done.report;
        assert_eq!((work, overruns, lost), (whole, 0, 0));
        let [w] = done.report.warnings.as_slice() else {
            panic!("{:?}", done.report.warnings);
        };
        let WarningKind::ThinBehindPick { at_least, .. } = w.kind else {
            panic!("{w:?}");
        };
        let least = at_least.unwrap().mm();
        assert!(least <= 2.0 && least > 2.0 - 1e-5, "{least}");
        for limit in 0..whole {
            let (said, overruns, lost) = look(limit);
            assert!(matches!(said, Err(OffsetError::Exhausted)), "{limit}");
            assert!(overruns == 1 && lost > limit, "{limit}: {overruns} {lost}");
        }
    }

    /// A cube of 20 with its underside in nine, the middle one picked, beside the same cube hollow from 1e-4 up and
    /// open at the top, both made smaller by one factor. The floor looks up and the underside down, so it is a wall however near the
    /// two are, and is never taken for the outside: at 1.1e-5 between them, at 1e-5, and nearer.
    #[test]
    fn a_floor_that_all_but_touches_the_underside_is_a_wall() {
        use scx_num::math::Affine;
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let cube = boxed([0.0; 3], [20.0; 3], cx);
        let hole = boxed([2.0, 2.0, 1e-4], [18.0, 18.0, 24.0], cx);
        let hollow = boolean(&cube, &hole, BooleanOp::Subtract, cx).unwrap().body;
        let below = |b: &Brep| -> Vec<FaceId> {
            let low = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z == 0.0);
            b.faces().filter(low).map(scx_brep::Face::id).collect()
        };
        let mut nine = cube.clone();
        for at in [8.0, 12.0] {
            for (z, x) in [(Vec3::X, Vec3::Y), (Vec3::Y, Vec3::X)] {
                let at = Frame::new(Point3::ORIGIN + z * at, z, x).unwrap();
                let plane = Surface::Plane(scx_surface::Plane::new(at));
                let tool = [scx_boolean::Tool::Surface(&plane)];
                let split = scx_boolean::split_faces(&nine, &below(&nine), &tool, cx);
                nine = split.unwrap().body;
            }
        }
        assert_eq!(below(&nine).len(), 9);
        for by in [1.0, 0.11, 0.1, 0.099, 0.05] {
            let scale = Affine::uniform_scaling(Point3::ORIGIN, by).unwrap();
            let [body, made] = [&nine, &hollow].map(|b| {
                let mut draft = b.edit();
                draft.transform(&scale, &doc).unwrap();
                draft.finish(&doc).unwrap().0
            });
            let mid = |f: &&FaceId| {
                let at = body.face(**f).unwrap().bounding_box().unwrap();
                [at.min().x, at.min().y].iter().all(|&c| c > 5.0 * by)
                    && [at.max().x, at.max().y].iter().all(|&c| c < 15.0 * by)
            };
            let pick = *below(&body).iter().find(mid).unwrap();
            let budget = &mut Budget::unlimited();
            let walls = cavity_walls(&body, body.faces(), &made, made.faces(), budget, cx).unwrap();
            // the floor and four sides
            assert_eq!(walls.len(), 5, "{by}");
            let aim = scx_surface::Aim::Width(1e-9);
            let gap = scx_bodyq::faces_contact(&body, &[pick], &made, &walls, aim, budget, cx.stop);
            let (least, want) = (gap.unwrap().gap.lower(), 1e-4 * by);
            assert!(
                least <= want + 1e-12 && least > want - 2e-9,
                "{by}: {least}"
            );
        }
    }

    /// The same of a round face: a ball cut off flat, and one so little smaller that the two are one surface to the resolution. The
    /// smaller one with its material inside, as the outside has it, and the hollow it leaves in the larger, which has it on the other side.
    #[test]
    fn a_round_wall_that_all_but_touches_the_outside_is_a_wall() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let cut = |r: f64, cx: &mut Cx<'_>| {
            let z = Vec3::Z;
            let at = Frame::new(Point3::ORIGIN, z, Vec3::X).unwrap();
            let ball = scx_make::sphere(&at, Length::from_mm(r), cx).unwrap().body;
            let above = boxed([-9.0, -9.0, 3.0], [9.0, 9.0, 12.0], cx);
            boolean(&ball, &above, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        };
        let body = cut(5.0, cx);
        let sides = by_surface(&body, body.faces(), &mut Budget::unlimited(), cx).unwrap();
        let shown = |b: &Brep, cx: &Cx<'_>| -> Vec<bool> {
            let round = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Sphere(_));
            let budget = &mut Budget::unlimited();
            b.faces()
                .filter(round)
                .map(|f| on_outside(&body, &sides, b, f, budget, cx).unwrap())
                .collect()
        };
        assert_eq!(shown(&body, cx), [true]);
        for thin in [1e-3, 1.1e-5, 1e-5, 5e-6] {
            let small = cut(5.0 - thin, cx);
            assert_eq!(shown(&small, cx), [false], "{thin}");
        }
        // the block round the ball: the very sphere, with the material on its other side
        let block = boxed([-9.0; 3], [9.0, 9.0, 3.0], cx);
        let around = boolean(&block, &body, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        assert_eq!(shown(&around, cx), [false]);
    }

    /// A circle that touches a line, in a turned plane: how far a stretch of it stays from the line is told near the touch with stretches no
    /// shorter than a quarter of the way there, and never as more than it is; and a stretch by the touch itself runs on the line.
    #[test]
    fn a_circle_that_touches_a_line_is_told_from_it_near_the_touch() {
        let z = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap().as_vec();
        let x = z.cross(Vec3::X).normalized().unwrap().as_vec();
        let at = Frame::new(Point3::new(3.0, -7.0, 11.0), z, x).unwrap();
        let (o, y) = (at.origin(), z.cross(x));
        let circle = scx_curve::Circle::new(at, Length::from_mm(5.0), Sense::Forward).unwrap();
        let circle = Curve::Circle(circle);
        let line = scx_curve::Line::through(o + x * 5.0 - y * 4.0, o + x * 5.0 + y * 4.0).unwrap();
        let ends = Extent1d::new(0.0, 1.0).unwrap();
        let line = EdgeShape::Curve {
            curve: Curve::Line(line),
            interval: ends,
        };
        for k in 1..14 {
            // a quarter of the way there on either side
            let s = scx_num::fmath::powi(0.5, k);
            let (apart, on) = beside_line(&circle, [0.75 * s, 1.25 * s], &line, 1e-9);
            let nearest = 5.0 * (1.0 - scx_num::fmath::cos(0.75 * s));
            assert!(
                apart > 0.0 && apart <= nearest + 1e-13,
                "{s}: {apart} {nearest}"
            );
            assert!(!on, "{s}");
        }
        assert_eq!(
            beside_line(&circle, [-1e-5, 1e-5], &line, 1e-9),
            (0.0, true)
        );
        assert_eq!(
            beside_line(&circle, [-1e-4, 1e-4], &line, 1e-9),
            (0.0, false)
        );
    }

    /// A straight stretch 3/8192 long that runs up to an edge square to it, across it at `y` = 3e-5 and short of it at -3e-5, with its parameter
    /// from 0 and from places where a step of the parameter is coarse: at 1e12 the middle is rounded to two thirds of the way. Never told as
    /// farther than it is, and told where the steps are fine (review 1408M).
    #[test]
    fn a_stretch_is_never_told_farther_from_a_line_than_it_is_however_coarse_its_parameter() {
        let long = 3.0 / 8192.0;
        for (y, least) in [(3e-5, 0.0), (-3e-5, 3e-5)] {
            let line =
                scx_curve::Line::through(Point3::new(-1.0, y, 0.0), Point3::new(1.0, y, 0.0));
            let edge = EdgeShape::Curve {
                curve: Curve::Line(line.unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            for a in [0.0, 1e3, 1e6, 1e9, 1e12, -1e12] {
                let own = scx_curve::Line::new(Point3::new(0.0, -a, 0.0), Vec3::Y).unwrap();
                let (apart, on) = beside_line(&Curve::Line(own), [a, a + long], &edge, 1e-9);
                assert!(!on && apart >= 0.0 && apart <= least, "{y} {a}: {apart}");
                assert!(a != 0.0 || apart >= 0.999 * least, "{y}: {apart}");
            }
        }
    }

    /// Work of attempts refused one after another is told once, with the one that builds, which had what they left of the grant; one
    /// refused or declined leaves it noted. What the scratch held before, and what the built one notes itself, stay.
    #[test]
    fn the_work_of_refused_attempts_is_told_with_the_one_that_builds() {
        let doc = Document::default();
        let body = scx_make::block(
            &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
            [Length::from_mm(1.0); 3],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let run = |grant: u64| {
            let mut p = PlainCx::with_budget(grant);
            let cx = &mut p.cx(&doc);
            cx.scratch.note_unreported(1000);
            cx.scratch.note_charged(500);
            let tried = Tried::new(cx);
            // 30 charged and 7 of them noted, then a decline of 5 noted, of which the larger count is told
            cx.scratch.note_charged(30);
            cx.scratch.note_unreported(7);
            let none = tried.next_if(cx, |cx| {
                cx.scratch.note_charged(5);
                cx.scratch.note_unreported(5);
                Ok(None)
            });
            assert!(matches!(none, Ok(None)) || grant < 35);
            assert_eq!(tried.refused(cx).spent, 30 + 5 * u64::from(grant >= 30));
            let made = tried.next(4, cx, |cx| {
                assert_eq!(cx.settings.budget, grant - 39);
                cx.scratch.note_charged(20);
                cx.scratch.note_unreported(3);
                Ok(Done::new(
                    body.clone(),
                    Changes::default(),
                    Report::empty(20),
                ))
            });
            let told = made.map(|d| {
                let Report { work, .. } = d.report;
                work
            });
            (told, cx.scratch.charged(), cx.scratch.unreported())
        };
        assert!(matches!(run(59), (Ok(55), 555, 1003)), "{:?}", run(59));
        // nothing left for the last: the refused work is noted still
        assert!(matches!(run(38), (Err(OffsetError::Exhausted), 535, 1012)));
    }

    /// What it takes to leave the covered picks out before the second shell is in that shell's report, or with the work no report carries,
    /// once: the grant that is needed is the sum, one unit less is `Exhausted`, and what comes after has only the rest (review 1410K).
    #[test]
    fn leaving_the_covered_picks_out_is_told_once() {
        let doc = Document::default();
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let size = [10.0, 11.0, 12.0].map(Length::from_mm);
        let made = scx_make::block(&at, size, &mut PlainCx::new().cx(&doc));
        let body = made.unwrap().body;
        let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let shut = |picks: &[FaceId], work: u64| {
            let mut said = Report::empty(work);
            said.warnings.extend(picks.iter().map(|&f| Warning {
                entity: Entity::Face(f),
                kind: WarningKind::PickNotHonoured {
                    why: NotHonoured::ShellSealed,
                },
            }));
            said
        };
        let wall = |t: f64| (Length::from_mm(t), Join::Extend);
        let (told, spent) = (20, 20);
        for (open, covered) in [(1, 1), (2, 1), (3, 2), (6, 1), (6, 6)] {
            let case = format!("{open} open, {covered} covered");
            let (open, covered) = (&faces[..open], &faces[..covered]);
            let own = (open.len() + covered.len()) as u64;
            let (thickness, join) = wall(-1.0);
            let left = &open[covered.len()..];
            let second = shell(&body, left, thickness, join, &mut PlainCx::new().cx(&doc));
            let Report { work: second, .. } = second.unwrap().report;
            let whole = spent + own + second;
            let run = |grant: u64, look: usize| {
                let mut p = PlainCx::with_budget(grant);
                let cx = &mut p.cx(&doc);
                let said = shut(covered, told);
                let done = as_unpicked(&body, open, wall(-1.0), said, spent, cx);
                let charged = cx.scratch.charged();
                let done = done.and_then(|done| {
                    let Report { work, .. } = done.report;
                    assert_eq!(work, whole, "{case}");
                    assert_eq!(charged, own + second, "{case}");
                    on_balance(done, cx, |_, budget, cx| pay(budget, look, cx.stop))
                });
                (done.map(|_| ()), cx.scratch.overruns())
            };
            assert!(matches!(run(whole, 0), (Ok(()), 0)), "{case}");
            for short in 1..=own + 1 {
                let (got, overruns) = run(whole - short, 0);
                assert!(matches!(got, Err(OffsetError::Exhausted)), "{case} {short}");
                assert!(overruns > 0, "{case} {short}");
            }
            // the balance after it has the rest and no more
            assert!(matches!(run(whole + 3, 3), (Ok(()), 0)), "{case}");
            let (got, overruns) = run(whole + 3, 4);
            assert!(matches!(got, Err(OffsetError::Exhausted)), "{case}");
            assert_eq!(overruns, 1, "{case}");

            // a second shell that is refused: a wall of 20 in a block of 10 to 12
            let (thickness, join) = wall(-20.0);
            let (mut p, mut q) = (PlainCx::new(), PlainCx::new());
            let (cx, alone) = (&mut p.cx(&doc), &mut q.cx(&doc));
            assert!(
                shell(&body, left, thickness, join, alone).is_err(),
                "{case}"
            );
            let tried = Tried::new(cx);
            let refused = as_unpicked(&body, open, wall(-20.0), shut(covered, told), spent, cx);
            assert!(refused.is_err(), "{case}");
            let (lost, charged) = (alone.scratch.unreported(), alone.scratch.charged());
            assert_eq!(cx.scratch.unreported(), told + own + lost, "{case}");
            assert_eq!(cx.scratch.charged(), own + charged, "{case}");
            // what `kept_thin` starts from
            assert_eq!(tried.work(cx), own + charged.max(told + lost), "{case}");
        }
    }

    /// The edges of a face are paid for as they are read, not after: a short grant and a stop end the reading on the way, and the
    /// look for what a shell left of the face with them.
    #[test]
    fn the_rims_of_a_face_are_paid_for_one_by_one() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let (body, made) = posts(16, cx);
        let face = body.faces().max_by_key(|f| f.uses().count()).unwrap();
        let all = face.uses().count();
        assert!(all > 16, "{all}");
        let stop = Stop::new();
        for grant in [0, 1, all / 2, all - 1] {
            let mut read = 0;
            let uses = face.uses().inspect(|_| read += 1);
            let got = rims(uses, &mut Budget::new(grant as u64), &stop);
            assert!(matches!(got, Err(OffsetError::Exhausted)), "{grant}");
            assert_eq!(read, grant + 1);
        }
        let mut read = 0;
        let uses = face.uses().inspect(|_| {
            read += 1;
            if read == 5 {
                stop.set();
            }
        });
        let got = rims(uses, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(OffsetError::Stopped)));
        assert_eq!(read, 5);
        let look = |grant: u64| {
            let budget = &mut Budget::new(grant);
            (left_of(&body, face, &made, budget, cx), budget.used())
        };
        let (left, whole) = look(u64::MAX);
        assert_eq!(left.unwrap(), Some(Left::Whole));
        for grant in (0..64).map(|k| whole * k / 64).chain([whole - 1]) {
            assert!(
                matches!(look(grant).0, Err(OffsetError::Exhausted)),
                "{grant}"
            );
        }
        assert_eq!(look(whole).1, whole);
    }

    /// A rim of 256 edges against one as long: 65,536 pairs, all paid for, none in the dark. A short grant ends the search
    /// on the way as a spent budget, and a stop within a block of the pair it was set at.
    #[test]
    fn a_long_rim_is_compared_on_the_budget_and_stops_in_a_row() {
        use core::sync::atomic::{AtomicUsize, Ordering};
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let ring = |r: f64, cx: &mut Cx<'_>| {
            let at = |k: u32| {
                let a = f64::from(k) * core::f64::consts::PI / 128.0;
                Point2::new(r * scx_num::fmath::cos(a), r * scx_num::fmath::sin(a))
            };
            let sides = (0..256).map(|k| scx_planar::Segment::line(at(k), at(k + 1)));
            let region =
                scx_planar::Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
            let up = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
            let at = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            scx_make::extrude(&region, &at, up, cx).unwrap().body
        };
        let (a, b) = (ring(20.0, cx), ring(20.5, cx));
        let rim = |b: &Brep| -> Vec<EdgeId> {
            let top = b.faces().max_by_key(|f| f.uses().count()).unwrap();
            top.uses().map(|u| u.edge().id()).collect()
        };
        let (own, other) = (rim(&a), rim(&b));
        assert_eq!([own.len(), other.len()], [256; 2]);
        let of = || (&a, own.iter().copied());
        let stop = Stop::new();
        let run = |grant: u64| {
            let mut look = Budget::new(grant);
            let by = (&b, other.iter().copied());
            let found = any_runs_on(of(), by, 5e-6, &mut look, &stop);
            (found, look.used())
        };
        let (found, whole) = run(u64::MAX);
        assert_eq!((found.unwrap(), whole), (false, 65_536));
        for grant in [0, 1, 63, 64, 100, 5_000, 65_535] {
            assert!(
                matches!(run(grant).0, Err(OffsetError::Exhausted)),
                "{grant}"
            );
        }
        for at in [1_usize, 100, 300, 40_000] {
            let (stop, read) = (Stop::new(), AtomicUsize::new(0));
            let by = other.iter().copied().inspect(|_| {
                if read.fetch_add(1, Ordering::Relaxed) + 1 == at {
                    stop.set();
                }
            });
            let found = any_runs_on(of(), (&b, by), 5e-6, &mut Budget::unlimited(), &stop);
            assert!(matches!(found, Err(OffsetError::Stopped)), "{at}");
            let read = read.load(Ordering::Relaxed);
            assert!((at..at + 64).contains(&read), "{at}: {read}");
        }
    }

    /// Two long nets stored apart are the same only when read to their ends: each pair pays for its knots and poles, before it is read,
    /// so the work grows with both the rim and the nets. Nets of other lengths cost a look.
    #[test]
    fn rims_of_long_nets_pay_for_what_is_read() {
        use core::sync::atomic::{AtomicUsize, Ordering};
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let size = [Length::from_mm(10.0); 3];
        let plain = scx_make::block(&Frame::WORLD, size, cx).unwrap().body;
        let e = plain.edges().next().unwrap().id();
        // the edge as a net of degree 1 with a knot at each of `spans` steps
        let long = |spans: u32| {
            let g = plain.edge(e).unwrap();
            let EdgeShape::Curve { curve, interval } = g.shape() else {
                panic!("no curve");
            };
            let at = |k: u32| interval.min() + interval.length() * f64::from(k) / f64::from(spans);
            let knots: Vec<f64> = [at(0)]
                .into_iter()
                .chain((0..=spans).map(at))
                .chain([at(spans)])
                .collect();
            let poles = (0..=spans)
                .map(|k| curve.point(at(k)))
                .map(|p| [p.x, p.y, p.z]);
            let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
            let net = scx_nurbs::NurbsCurve::new(knots, poles.collect(), None).unwrap();
            let interval = net.domain();
            let mut d = plain.edit();
            d.edge_mut(e).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Nurbs(net.into()),
                interval,
            };
            d.finish(&doc).unwrap().0
        };
        let run = |a: &Brep, b: &Brep, rim: usize, grant: u64| {
            let (mut look, rim) = (Budget::new(grant), vec![e; rim]);
            let by = (b, rim.iter().copied());
            let found = any_runs_on((a, [e].into_iter()), by, 5e-6, &mut look, &Stop::new());
            (found, look.used())
        };
        for spans in [100, 400] {
            let (a, b) = (long(spans), long(spans));
            for rim in [64, 256] {
                // a look each, and the knots and poles of each
                let want = u64::try_from(rim).unwrap() * u64::from(1 + (spans + 3) + (spans + 1));
                let (found, work) = run(&a, &b, rim, u64::MAX);
                assert_eq!((found.unwrap(), work), (true, want), "{spans} {rim}");
                assert!(run(&a, &b, rim, want).0.unwrap());
                for grant in [0, 63, 64, want / 2, want - 1] {
                    let short = run(&a, &b, rim, grant).0;
                    assert!(matches!(short, Err(OffsetError::Exhausted)), "{grant}");
                }
            }
        }
        // the looks at an opening's rim, which pay for the pairs themselves, pay as much for the nets
        let (a, b) = (long(100), long(100));
        let shape = |b: &Brep| b.edge(e).unwrap().shape().clone();
        let (own, other, line) = (shape(&a), shape(&b), shape(&plain));
        let paid = |e: &EdgeShape, grant: u64| {
            let mut look = Budget::new(grant);
            let done = pay_same_reads(e, &[&other, &line, &other], &mut look, &Stop::new());
            (done, look.used())
        };
        assert!(matches!(paid(&own, 408), (Ok(()), 408)));
        assert!(matches!(paid(&own, 407).0, Err(OffsetError::Exhausted)));
        assert!(matches!(paid(&line, 0), (Ok(()), 0)));
        let (a, b) = (long(100), long(101));
        let (found, work) = run(&a, &b, 64, u64::MAX);
        assert_eq!((found.unwrap(), work), (false, 64));
        // a stop set while a block is gathered is heard before its nets are read
        let (stop, read, rim) = (Stop::new(), AtomicUsize::new(0), [e; 256]);
        let by = rim.iter().copied().inspect(|_| {
            if read.fetch_add(1, Ordering::Relaxed) == 70 {
                stop.set();
            }
        });
        let mut look = Budget::unlimited();
        let found = any_runs_on((&a, [e].into_iter()), (&a, by), 5e-6, &mut look, &stop);
        assert!(matches!(found, Err(OffsetError::Stopped)));
        assert_eq!(look.used(), 64 * (1 + 103 + 101) + 64);
    }

    /// An opening is whole where it stays itself and no other goes into it, as `kept` says face by face,
    /// for a unit a record and a face, however many of either.
    #[test]
    fn the_openings_a_join_leaves_whole_are_read_once() {
        let ids = |of: core::ops::Range<u32>| of.map(FaceId::from_raw);
        let opened: BTreeSet<FaceId> = ids(300..600).collect();
        let mut joined = EntityChanges::default();
        joined.removed = ids(0..300).collect();
        // two openings in one, and one that goes into a face that isn't open
        for (survivor, gone) in [(310, 311), (700, 320)] {
            joined.merged.push(scx_brep::Merge {
                survivor: FaceId::from_raw(survivor),
                absorbed: vec![FaceId::from_raw(gone)],
                taken: vec![],
            });
        }
        let read = |grant: Option<u64>, stop: &Stop| {
            let mut budget = grant.map_or_else(Budget::unlimited, Budget::new);
            let work = &mut crate::thread_bands::Work {
                budget: &mut budget,
                stop,
            };
            (left_whole(&opened, &joined, work), budget.used())
        };
        let stop = Stop::new();
        let (whole, took) = read(None, &stop);
        let by_kept = |o: FaceId| (opened.iter()).all(|&p| (p == o) == joined.kept(p).contains(&o));
        let right: BTreeSet<FaceId> = opened.iter().copied().filter(|&o| by_kept(o)).collect();
        assert_eq!(right.len(), 297);
        assert_eq!(whole.ok(), Some(right));
        assert_eq!(took, 300 + 4 + 2 * 300);
        for grant in [0, 299, 304, took - 1] {
            assert!(read(Some(grant), &stop).0.is_err(), "{grant}");
        }
        stop.set();
        assert!(read(None, &stop).0.is_err());
    }

    /// A ball's pieces go on one sphere all of them, or the shell is refused at the one that does not:
    /// its fit unavailable, unproved, or with its edge raised, whichever piece it is, the one between the
    /// others too. None is passed over (t2 1270X).
    #[test]
    fn a_ball_in_pieces_goes_on_one_sphere_whole_or_is_refused() {
        use scx_boolean::{Tool, split_faces};
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let at = |o: [f64; 3], z: Vec3, x: Vec3| {
            Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
        };
        let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
        // the ball of radius 5 between z = 1 and z = 3, its round side in three by x = -1.5 and 1.5
        let ball = scx_make::sphere(&at([0.0; 3], z, x), mm(5.0), cx).unwrap();
        let slab = scx_make::block(&at([-9.0, -9.0, 1.0], z, x), [18.0, 18.0, 2.0].map(mm), cx);
        let mut body = boolean(&ball.body, &slab.unwrap().body, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let round = |b: &Brep| -> Vec<FaceId> {
            let on = |f: &scx_brep::Face<'_>| !matches!(f.surface(), Surface::Plane(_));
            b.faces().filter(on).map(scx_brep::Face::id).collect()
        };
        for cut in [-1.5, 1.5] {
            let plane = Surface::Plane(scx_surface::Plane::new(at([cut, 0.0, 0.0], x, y)));
            body = split_faces(&body, &round(&body), &[Tool::Surface(&plane)], cx)
                .unwrap()
                .body;
        }
        let open = round(&body);
        let nets = scx_bodyq::nurbs_twin_of(&body, &open).unwrap().body;
        let read = analytic(&nets, cx).unwrap().unwrap().0;
        let balls = open_balls(&read, &open, cx).unwrap();
        let none = &mut [][..];
        assert_eq!(balls.len(), open.len());
        let first = *balls.first_key_value().unwrap().1;
        let moved: Vec<FaceId> = (balls.iter())
            .filter(|&(_, s)| *s != first)
            .map(|(&f, _)| f)
            .collect();
        // one of them has open pieces on both its sides
        let sides = |f: FaceId| {
            let near: BTreeSet<FaceId> = beside(&read, f).filter(|g| open.contains(g)).collect();
            near.len()
        };
        assert!(moved.iter().any(|&f| sides(f) > 1), "{moved:?}");
        let fit = |draft: &Draft, on: &Surface, loops: &[Vec<(EdgeId, Sense)>]| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            draft.fitted_loops(on, loops, &[], &doc, Proofs::Prove, &mut budget, &stop)
        };
        let one = on_one_ball(&read, &balls, none, doc, |d, _, on, loops| {
            fit(d, on, loops)
        })
        .unwrap()
        .unwrap();
        for &f in &open {
            assert_eq!(*one.face(f).unwrap().surface(), Surface::Sphere(first));
        }
        // a piece whose net was repaired says how far that is from the sphere it is put on, and is refused where
        // that is past the zone
        let zone = read.resolution().zone().mm();
        let told = |within: f64| {
            let mut repairs = [(moved[0], Repair { by: 0.0, within })];
            let made = on_one_ball(&read, &balls, &mut repairs, doc, |d, _, on, loops| {
                fit(d, on, loops)
            });
            (made, repairs[0].1.within)
        };
        let (made, within) = told(1e-9);
        assert!(made.is_ok() && within > 1e-9 && within < 1.001e-9);
        assert!(matches!(
            told(zone).0,
            Err(OffsetError::Unsupported(OffsetUnsupported::Shell(ShellWhy::SplitBall { face })))
                if face == moved[0]
        ));
        let edge = read.edges().next().unwrap().id();
        let sound = FittedUse {
            edge,
            bound: 1e-6,
            proved: true,
            deferred: false,
            fits: 1,
            raise: None,
        };
        let raise = scx_brep::op::Raise {
            entity: Entity::Edge(edge),
            before: scx_num::units::Accuracy::ZERO,
            after: scx_num::units::Accuracy::ZERO,
        };
        let unsound = [
            FittedUse {
                proved: false,
                ..sound
            },
            FittedUse {
                deferred: true,
                ..sound
            },
            FittedUse {
                raise: Some(raise),
                ..sound
            },
        ];
        for &bad in &moved {
            for how in 0..=unsound.len() {
                let made = on_one_ball(&read, &balls, none, doc, |d, f, on, loops| {
                    if f != bad {
                        return fit(d, on, loops);
                    }
                    if how == 0 {
                        let cause = FitCause::WideBand;
                        return Err(PcurveWriteError::Fit { edge, cause });
                    }
                    fit(d, on, loops).map(|(l, _)| (l, vec![unsound[how - 1]]))
                });
                assert!(
                    matches!(
                        made,
                        Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                            ShellWhy::SplitBall { face }
                        ))) if face == bad
                    ),
                    "{bad:?}, {how}"
                );
            }
        }
        // a piece read as the ball whose face is still on its net
        let mut draft = read.edit();
        let net = nets.face(moved[0]).unwrap().record().clone();
        draft.edit_face(moved[0], |rec| {
            (rec.surface, rec.loops) = (net.surface, net.loops);
        });
        let left = draft.finish(&doc).unwrap().0;
        let again = open_balls(&left, &open, cx).unwrap();
        assert_eq!(again.len(), open.len());
        let made = one_balls(&left, &again, none, cx);
        assert!(matches!(
            made,
            Err(OffsetError::Unsupported(OffsetUnsupported::Shell(ShellWhy::SplitBall { face })))
                if face == moved[0]
        ));
    }

    /// #29729 (row PF4751): a closed inward shell whose result has no region more than the
    /// body (the body itself) lost its cavity; one with the cavity did not, and neither an
    /// opened shell nor an outward one is judged by the count.
    #[test]
    fn a_closed_inward_shell_without_a_region_more_than_the_body_lost_its_cavity() {
        let doc = Document::default();
        let block = |cx: &mut Cx<'_>| {
            scx_make::block(
                &Frame::WORLD,
                [
                    Length::from_mm(4.0),
                    Length::from_mm(4.0),
                    Length::from_mm(4.0),
                ],
                cx,
            )
            .unwrap()
            .body
        };
        let body = block(&mut PlainCx::new().cx(&doc));
        let none = BTreeSet::new();
        assert!(lost_cavity(&body, &body, &none, -1.0));
        let hollow = shell(
            &body,
            &[],
            Length::from_mm(-1.0),
            Join::Extend,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        assert_eq!(hollow.regions().len(), body.regions().len() + 1);
        assert!(!lost_cavity(&body, &hollow, &none, -1.0));
        let top: BTreeSet<FaceId> = body.faces().take(1).map(scx_brep::Face::id).collect();
        assert!(!lost_cavity(&body, &body, &top, -1.0));
        assert!(!lost_cavity(&body, &body, &none, 1.0));
    }

    /// The pin's #36335 (`an_offset_not_certified_counts_as_a_thin_feature`): a screw flank's
    /// offset not proved regular sends a closed shell on to its thin features taken off, as one
    /// that folds does; one whose budget ran out does not.
    #[test]
    fn a_screw_flank_not_proved_regular_counts_as_a_thin_feature() {
        use scx_surface::ScrewedError;
        let doc = Document::default();
        let sizes = [Length::from_mm(1.0); 3];
        let body = scx_make::block(&Frame::WORLD, sizes, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let face = body.faces().next().unwrap().id();
        let refused = |why| {
            screw_may_fold(&OffsetError::Faces(OffsetFacesError::Face {
                face,
                cause: OffsetSurfaceError::Surface(SurfaceOffsetError::Screwed(why)),
            }))
        };
        assert!(refused(ScrewedError::NotRegular));
        assert!(refused(ScrewedError::Fold { from: 0.0, to: 1.0 }));
        assert!(!refused(ScrewedError::Exhausted));
    }

    #[test]
    fn a_surface_is_the_same_object_by_value_or_by_allocation_never_by_equal_nets() {
        let plane = scx_surface::Plane::new(Frame::WORLD);
        let moved = plane.offset(Length::from_mm(1e-9)).unwrap().0;
        assert!(same_surface(&Surface::Plane(plane), &Surface::Plane(plane)));
        assert!(!same_surface(
            &Surface::Plane(plane),
            &Surface::Plane(moved)
        ));
        let over = Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)).unwrap();
        let net = Arc::new(Surface::Plane(plane).to_nurbs(&over).unwrap());
        let a = Surface::Nurbs(Arc::clone(&net));
        // The same net, a second allocation: equal, but not the same object.
        let b = Surface::Nurbs(Arc::new((*net).clone()));
        assert!(same_surface(&a, &a.clone()));
        assert_eq!(a, b);
        assert!(!same_surface(&a, &b));
        assert!(!same_surface(&a, &Surface::Plane(plane)));
    }

    #[test]
    fn a_cavity_s_copies_of_the_gated_offset_are_its_faces_but_one_whose_surface_moved() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let body = scx_make::block(&Frame::WORLD, [20.0, 16.0, 10.0].map(Length::from_mm), cx)
            .unwrap()
            .body;
        let top = body
            .faces()
            .find(|f| f.bounding_box().unwrap().min().z > 9.0)
            .unwrap()
            .id();
        let opened = BTreeSet::from([top]);
        let asks: Vec<(FaceId, Length)> = body
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&f| f != top)
            .map(|f| (f, Length::from_mm(-2.0)))
            .collect();
        let gated =
            crate::join::offset_faces_opened(&body, &asks, &opened, Join::Extend, cx).unwrap();
        // A block's cavity is gated as it stands.
        assert!(matches!(gated.passed, Some(Passed::Result)));
        let other = gated.done;
        let rims = direct(
            &body,
            &other,
            &opened,
            &BTreeMap::new(),
            true,
            (&mut Budget::new(u64::MAX), &Stop::new()),
        );
        let rims = rims.unwrap().unwrap();
        let mut draft = body.edit();
        let copies = inward(
            &mut draft,
            &body,
            (&other.body, &other.changes),
            &rims,
            pair(&body).unwrap(),
        )
        .unwrap();
        let (made, _) = draft.finish(cx.doc).unwrap();
        let all: BTreeSet<FaceId> = copies.faces.values().copied().collect();
        assert_eq!(all.len(), 5);
        assert_eq!(unchanged(&made, &other.body, &Passed::Result, &copies), all);
        // Had the gate passed a body with one face a nanometre off (a step after it moved
        // that face), that face's copy is asked again; no distance lets it through.
        let (&f, &copy) = copies.faces.iter().next().unwrap();
        let mut edit = other.body.edit();
        edit.edit_face(f, |r| {
            if let Surface::Plane(p) = &r.surface {
                r.surface = Surface::Plane(p.offset(Length::from_mm(1e-9)).unwrap().0);
            }
        })
        .unwrap();
        let (before, _) = edit.finish(cx.doc).unwrap();
        let mut rest = all.clone();
        rest.remove(&copy);
        assert_eq!(
            unchanged(&made, &other.body, &Passed::Before(before), &copies),
            rest
        );
    }

    /// A 30 x 20 x 10 box rounded 1.3 on its upright edges, then 1.29 round its top, its bottom
    /// and its cavity 0.5 in: four corner rounds moved in place with their supports. The top's
    /// round is asked by its radius, or by the width between its feet (`by_width`): the same
    /// round, whose corners then have no exact net and are fitted (row `PF10176`).
    fn rounded_box_s_cavity(
        by_width: bool,
        cx: &mut Cx<'_>,
    ) -> (Brep, BTreeSet<FaceId>, crate::join::Gated) {
        let block = scx_make::block(&Frame::WORLD, [30.0, 20.0, 10.0].map(Length::from_mm), cx)
            .unwrap()
            .body;
        let round = |b: &Brep, size, cx: &mut Cx<'_>, takes: &dyn Fn(f64, f64) -> bool| {
            let edges = b
                .edges()
                .filter(|e| {
                    e.bounding_box()
                        .is_some_and(|x| takes(x.min().z, x.max().z))
                })
                .map(scx_brep::Edge::id)
                .collect();
            let ask = scx_blend::BlendAsk {
                edges,
                size,
                section: scx_surface::blend::Section::Circle,
            };
            scx_blend::blend(b, &[ask], cx).unwrap().done.body
        };
        let radius = |r| scx_blend::Size::Radius(Length::from_mm(r));
        let top = if by_width {
            scx_blend::Size::ChordWidth(Length::from_mm(1.29 * core::f64::consts::SQRT_2))
        } else {
            radius(1.29)
        };
        let body = round(&block, radius(1.3), cx, &|lo, hi| hi - lo > 9.0);
        let body = round(&body, top, cx, &|lo, _| lo > 9.999);
        let bottom = body
            .faces()
            .find(|f| f.bounding_box().unwrap().max().z < 0.1)
            .unwrap()
            .id();
        let asks: Vec<(FaceId, Length)> = body
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&f| f != bottom)
            .map(|f| (f, Length::from_mm(-0.5)))
            .collect();
        let opened = BTreeSet::from([bottom]);
        let gated =
            crate::join::offset_faces_opened(&body, &asks, &opened, Join::Extend, cx).unwrap();
        (body, opened, gated)
    }

    /// Row `PF8713`: the body the corners' move was gated on is the cavity, so none of the
    /// cavity's own pairs is asked again in the shell; and each corner is seen clear of the four
    /// faces across its edges, which under Sample are then not asked and owed. Its edge at the top
    /// dips under two of them carried on, by 6.3e-5, but 0.01 past where they end.
    #[test]
    fn a_rounded_box_s_corners_moved_in_place_are_asked_once() {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (body, opened, gated) = rounded_box_s_cavity(true, cx);
        assert!(matches!(gated.passed, Some(Passed::Result)));
        let other = gated.done;
        let clear = crate::moved_round::beside_moved(&other.body, |_, _| true);
        assert_eq!(clear.len(), 16);
        let rims = direct(
            &body,
            &other,
            &opened,
            &BTreeMap::new(),
            true,
            (&mut Budget::new(u64::MAX), &Stop::new()),
        );
        let rims = rims.unwrap().unwrap();
        let mut draft = body.edit();
        let copies = inward(
            &mut draft,
            &body,
            (&other.body, &other.changes),
            &rims,
            pair(&body).unwrap(),
        )
        .unwrap();
        let (made, _) = draft.finish(cx.doc).unwrap();
        let all: BTreeSet<FaceId> = copies.faces.values().copied().collect();
        assert_eq!(all.len(), 17);
        assert_eq!(unchanged(&made, &other.body, &Passed::Result, &copies), all);
        let owed = |proofs| {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = shell(
                &body,
                &[*opened.first().unwrap()],
                Length::from_mm(-0.5),
                Join::Extend,
                cx,
            )
            .unwrap();
            scx_brep::op::decided(&done.body)
                .iter()
                .any(|&(_, o)| o == Owed::MovedRoundBeside)
        };
        assert!(owed(Proofs::Sample));
        assert!(!owed(Proofs::Prove));
    }

    /// Row `PF8713`: no shell known makes a moved corner that cuts the face beside it, so the
    /// corner's net is bent by hand, its edges left where they are. Dented down inside the upright
    /// wall and out through it, it crosses the wall: the look does not pass the pair, and the
    /// gate, which then asks it in full, refuses the body. Bent up as a whole, it crosses no
    /// plane but stands past the top's, where its edges do not: that is a wrong body too, and the
    /// look does not pass it either. A corner on its exact net is held to the same: the proof that
    /// leaves the wall out (row `PF10176`) reads the bent net and does not give it. That proof
    /// never gives the top.
    #[test]
    fn a_moved_corner_that_cuts_its_neighbour_is_asked_in_full() {
        cuts_its_neighbour(true, |b| crate::moved_round::beside_moved(b, |_, _| true));
        cuts_its_neighbour(false, |b| {
            let mut clear = BTreeSet::new();
            crate::abuts::past_ends(b, &mut clear, &mut |_| Ok(())).unwrap();
            clear
        });
    }

    fn cuts_its_neighbour(by_width: bool, clear: impl Fn(&Brep) -> BTreeSet<(FaceId, FaceId)>) {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (_, _, gated) = rounded_box_s_cavity(by_width, cx);
        let cavity = gated.done.body;
        let across = |f: scx_brep::Face<'_>, is: &dyn Fn(&Surface) -> bool| {
            f.uses()
                .flat_map(|u| u.edge().fins())
                .filter_map(|n| cavity.face(n.face))
                .find(|g| g.id() != f.id() && is(g.surface()))
                .unwrap()
                .id()
        };
        let corner = cavity
            .faces()
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .unwrap();
        let top = across(corner, &|s| matches!(s, Surface::Plane(_)));
        let wall = across(
            corner,
            &|s| matches!(s, Surface::Cylinder(c) if c.frame().z().as_vec().z.abs() > 0.9),
        );
        let Surface::Cylinder(upright) = cavity.face(wall).unwrap().surface() else {
            panic!("the wall is a cylinder");
        };
        let axis = upright.frame().origin();
        let corner = corner.id();
        // the corner's inner control points moved by `by`, given each one's place
        let bent = |by: &dyn Fn([f64; 3]) -> [f64; 3]| {
            let mut draft = cavity.edit();
            draft
                .edit_face(corner, |r| {
                    let Surface::Nurbs(net) = &r.surface else {
                        panic!("the corner is a net");
                    };
                    let points = net.points();
                    let (rows, cols) = (points.nrows(), points.ncols());
                    let mut moved = Vec::with_capacity(rows * cols);
                    for i in 0..rows {
                        for j in 0..cols {
                            let p = *points.get(i, j).unwrap();
                            let inner = (1..rows - 1).contains(&i) && (1..cols - 1).contains(&j);
                            let d = if inner { by(p) } else { [0.0; 3] };
                            moved.push([p[0] + d[0], p[1] + d[1], p[2] + d[2]]);
                        }
                    }
                    let moved = scx_nurbs_surface::Net::new(rows, cols, moved).unwrap();
                    r.surface = Surface::Nurbs(Arc::new(net.with_points(moved).unwrap()));
                })
                .unwrap();
            draft.finish(&doc).unwrap().0
        };
        let named = |a: FaceId, b: FaceId| (a.min(b), a.max(b));
        assert!(clear(&cavity).contains(&named(corner, wall)));
        assert_eq!(clear(&cavity).contains(&named(corner, top)), by_width);

        // a smooth dent, nothing at the edges and full in the middle: down 4, out 0.4
        let cut = bent(&|p| {
            let (x, y) = (p[0] - axis.x, p[1] - axis.y);
            let off = scx_num::fmath::hypot(x, y);
            let c2 = off * off / 0.64;
            let round = 2.0 * x * y / (off * off);
            let dent = 4.0 * c2 * (1.0 - c2) * round;
            let dent = dent * dent;
            [0.4 * dent * x / off, 0.4 * dent * y / off, -4.0 * dent]
        });
        assert!(!clear(&cut).contains(&named(corner, wall)));
        let refused = crate::join::gate(&mut cut.clone(), cx).unwrap_err();
        let OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces, .. }) = &refused
        else {
            panic!("{refused:?}");
        };
        assert_eq!(named(faces[0], faces[1]), named(corner, wall));

        // up 3, past the top
        let past = bent(&|_| [0.0, 0.0, 3.0]);
        assert!(!clear(&past).contains(&named(corner, top)));
    }

    /// A half ball of 5 open at its dome, the flat moved in by 1: the cavity's cap runs from
    /// height 1 to the pole, its seam on the dome's own. That seam bounds neither cap, so the
    /// shell is written directly, a band between their two circles.
    /// Row `PF7708`: an inward rim is a part of its open face where its outer loop is that
    /// face's own and its hole lies inside it, and is asked against the body's faces elsewhere.
    #[test]
    fn a_rim_is_a_part_of_its_face_only_with_its_hole_inside_and_its_outer_loop_unchanged() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let body = scx_make::block(&Frame::WORLD, [20.0, 16.0, 10.0].map(Length::from_mm), cx)
            .unwrap()
            .body;
        let top = body
            .faces()
            .find(|f| f.bounding_box().unwrap().min().z > 9.0)
            .unwrap()
            .id();
        let opened = BTreeSet::from([top]);
        // The rim written from walls moved in, but the one at `x = 20` by `d`: inside the block,
        // or (as no shell asks) past it, where the hole leaves the face.
        let side = body
            .faces()
            .find(|f| f.bounding_box().unwrap().min().x > 19.0)
            .unwrap()
            .id();
        let mut written = |d: f64| {
            let asks: Vec<(FaceId, Length)> = body
                .faces()
                .map(scx_brep::Face::id)
                .filter(|&f| f != top)
                .map(|f| (f, Length::from_mm(if f == side { d } else { -2.0 })))
                .collect();
            let other = crate::join::offset_faces_opened(&body, &asks, &opened, Join::Extend, cx)
                .unwrap()
                .done;
            let rims = BTreeMap::from([(top, Rim::Hole)]);
            let mut draft = body.edit();
            inward(
                &mut draft,
                &body,
                (&other.body, &other.changes),
                &rims,
                pair(&body).unwrap(),
            )
            .unwrap();
            draft.finish(&doc).unwrap().0
        };
        let (inside, past) = (written(-2.0), written(2.0));
        assert!(part_of_its_face(&body, &inside, top, &Rim::Hole));
        assert!(!part_of_its_face(&body, &past, top, &Rim::Hole));
        // Row `PF11015`: the hole past the face is known to leave it, by more than the resolution;
        // every grant below the need runs out, and a stop is seen.
        let stop = Stop::new();
        let leaves = |made: &Brep, budget: &mut Budget| {
            hole_leaves_its_face((&body, made), top, &Rim::Hole, budget, &stop)
        };
        for (made, out) in [(&inside, false), (&past, true), (&written(1e-3), true)] {
            let mut whole = Budget::unlimited();
            assert_eq!(leaves(made, &mut whole).unwrap(), out);
            assert!(whole.used() > 0);
            let short = leaves(made, &mut Budget::new(whole.used() - 1));
            assert!(matches!(short, Err(OffsetError::Exhausted)));
        }
        stop.set();
        let halted = leaves(&past, &mut Budget::unlimited());
        assert!(matches!(halted, Err(OffsetError::Stopped)));
        // An edge of the outer loop restated: no longer the body's.
        let e = body.face(top).unwrap().uses().next().unwrap().edge().id();
        let mut edit = inside.edit();
        edit.edge_mut(e).unwrap().accuracy = Some(Arc::new(scx_num::cert::Recorded {
            acc: scx_num::units::Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            basis: scx_num::cert::Basis::Measured,
        }));
        let restated = edit.finish(&doc).unwrap().0;
        assert!(!part_of_its_face(&body, &restated, top, &Rim::Hole));
    }

    #[test]
    fn nested_caps_on_one_seam_are_a_band() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let ball = scx_make::sphere(&Frame::WORLD, mm(5.0), cx).unwrap().body;
        let low = Frame::new(Point3::new(-6.0, -6.0, -6.0), Vec3::Z, Vec3::X).unwrap();
        let below = scx_make::block(&low, [12.0, 12.0, 6.0].map(mm), cx)
            .unwrap()
            .body;
        let body = boolean(&ball, &below, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let of = |flat: bool| {
            let mut found = body
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Plane(_)) == flat);
            let face = found.next().unwrap().id();
            assert!(found.next().is_none());
            face
        };
        let (flat, dome) = (of(true), of(false));
        let opened = BTreeSet::from([dome]);
        let other =
            crate::join::offset_faces_opened(&body, &[(flat, mm(-1.0))], &opened, Join::Extend, cx)
                .unwrap()
                .done;
        // The two seams are one curve's.
        let seam = |b: &Brep| {
            let cap = cap(b, dome).unwrap();
            b.edge(cap.seam).unwrap().shape().clone()
        };
        assert!(runs_on(
            &seam(&other.body),
            &[seam(&body)],
            body.resolution().zone().mm()
        ));
        let rims = direct(
            &body,
            &other,
            &opened,
            &BTreeMap::new(),
            true,
            (&mut Budget::new(u64::MAX), &Stop::new()),
        );
        let rims = rims.unwrap().unwrap();
        assert!(matches!(rims.get(&dome), Some(Rim::Band(_))));
    }

    /// A closed shell handed to the check as the one open at a face is refused for a face with
    /// a wall of its own behind it.
    #[test]
    fn a_closed_shell_is_refused_as_an_open_one() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let body = scx_make::cylinder(&frame, mm(5.0), mm(10.0), cx)
            .unwrap()
            .body;
        for face in body.faces().map(scx_brep::Face::id) {
            let closed = shell(&body, &[], mm(-1.0), Join::Extend, cx).unwrap();
            assert!(matches!(
                declared(&body, &[face], -1.0, closed, cx),
                Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                    ShellWhy::OpeningLost { face: f }
                ))) if f == face
            ));
            let open = shell(&body, &[face], mm(-1.0), Join::Extend, cx).unwrap();
            assert!(open.report.warnings.is_empty());
        }
    }

    /// The closed shell of `body` by 1, handed to the check as `split`'s open at `face`, is refused
    /// as the opening lost.
    fn lost(split: &Brep, face: FaceId, body: &Brep, cx: &mut Cx<'_>) {
        let closed = shell(body, &[], Length::from_mm(-1.0), Join::Extend, cx).unwrap();
        assert!(matches!(
            declared(split, &[face], -1.0, closed, cx),
            Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                ShellWhy::OpeningLost { face: f }
            ))) if f == face
        ));
    }

    /// [`declared_openings`] of `done`, on what it leaves of the budget.
    fn declared(
        body: &Brep,
        open: &[FaceId],
        t: f64,
        done: Done<Shelled>,
        cx: &mut Cx<'_>,
    ) -> Result<(Done<Shelled>, Vec<FaceId>), OffsetError> {
        on_balance(done, cx, |done, budget, cx| {
            declared_openings(body, open, t, done, budget, cx)
        })
    }

    /// The look for openings that go whole costs what it reads, on a face of 96 sides: its uses and
    /// the cavity's, and the fins of its edges. It is the same beside thousands of slots of deleted
    /// faces, and no table over the body's faces is made for it.
    #[test]
    fn the_look_at_an_opening_of_many_sides_builds_no_table_of_all_faces() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let outline: Vec<_> = (0..96)
            .map(|i| {
                let turn =
                    |i: i32| scx_num::fmath::sin_cos(core::f64::consts::TAU * f64::from(i) / 96.0);
                let ((s, c), (t, d)) = (turn(i), turn((i + 1) % 96));
                let from = Point2::new(10.0 * c, 10.0 * s);
                scx_planar::Segment::line(from, Point2::new(10.0 * d, 10.0 * t))
            })
            .collect();
        let region = scx_planar::Region::new(outline, Vec::new(), doc.resolution()).unwrap();
        let prism = scx_taper::extrude(
            &region,
            &Frame::WORLD,
            scx_taper::Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
            scx_taper::Taper::new(0.0, scx_planar::Corner::Extend),
            &mut plain.cx(&doc),
        )
        .unwrap()
        .body;
        let foot = (prism.faces())
            .find(|f| f.uses().count() == 96 && f.bounding_box().unwrap().max().z < 5.0)
            .unwrap();
        let (record, foot) = (foot.record().clone(), foot.id());
        for gone in [0, 4096] {
            let mut draft = prism.edit();
            for _ in 0..gone {
                let spare = draft.add_face(record.clone()).unwrap();
                draft.remove_face(spare).unwrap();
            }
            let body = draft.finish(&doc).unwrap().0;
            let look = |limit: u64| {
                let mut budget = Budget::new(limit);
                let found = whole_rims(
                    &body,
                    &body,
                    &BTreeSet::from([foot]),
                    &mut budget,
                    &Stop::new(),
                );
                (found.map(|f| f.len()), limit - budget.remaining())
            };
            let all = 1 + 2 * 96 + 2 * 96;
            assert!(
                matches!(look(1000), (Ok(0), n) if n == all),
                "{:?}",
                look(1000)
            );
            assert!(matches!(look(all), (Ok(0), _)));
            for short in [0, 1, 192, 193, all - 1] {
                assert!(matches!(look(short), (Err(OffsetError::Exhausted), n) if n == short));
            }
            assert!(!body.has_use_tables(), "{gone}");
        }
    }

    /// The foot of a square plate, `half` its side, with the square `holes` through it, each by its middle and half its side.
    fn holed(half: f64, holes: &[[f64; 3]]) -> FaceRecord {
        let (plate, foot) = plate(half, holes);
        plate.face(foot).unwrap().record().clone()
    }

    /// That plate, 10 thick, and its foot.
    fn plate(half: f64, holes: &[[f64; 3]]) -> (Brep, FaceId) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let square = |[x, y, h]: [f64; 3]| -> Vec<scx_planar::Segment> {
            let at = |i: usize| {
                let [p, q] = [[-h, -h], [h, -h], [h, h], [-h, h]][i % 4];
                Point2::new(x + p, y + q)
            };
            (0..4)
                .map(|i| scx_planar::Segment::line(at(i), at(i + 1)))
                .collect()
        };
        let inner = holes.iter().map(|&h| square(h)).collect();
        let region =
            scx_planar::Region::new(square([0.0, 0.0, half]), inner, doc.resolution()).unwrap();
        let plate = scx_taper::extrude(
            &region,
            &Frame::WORLD,
            scx_taper::Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
            scx_taper::Taper::new(0.0, scx_planar::Corner::Extend),
            &mut plain.cx(&doc),
        )
        .unwrap()
        .body;
        let foot = (plate.faces()).find(|f| f.uses().all(|u| u.start().point().z.abs() < 1e-9));
        let foot = foot.unwrap().id();
        (plate, foot)
    }

    /// The loop of `f` whose hole is about `x`, `y`.
    fn hole_at(f: &FaceRecord, [x, y, h]: [f64; 3]) -> usize {
        // whichever way the plane's own axes run
        let off = |p: f64, q: f64| ((p.abs() - q).abs() - h).abs() < 1e-9;
        let near = |l: &LoopRecord| {
            let all = |x: f64, y: f64| {
                let at = |u: &EdgeUse| uv_ends(u).0;
                l.uses.iter().all(|u| off(at(u).x, x) && off(at(u).y, y))
            };
            all(x, y) || all(y, x)
        };
        f.loops.iter().position(near).unwrap()
    }

    /// Rings are taken where each stands alone between a hole and the cavity's, and not where one leaves
    /// the face, meets another or lies in it, or does not go round its hole; whatever order they come in.
    /// What is charged is enough, and one unit less ends as out of budget.
    #[test]
    fn rings_are_proved_apart_and_round_their_holes() {
        let (a, b) = ([5.0, 5.0, 2.0], [11.0, 6.0, 2.0]);
        for (grown, stands) in [
            ([[5.0, 5.0, 2.5], [11.0, 6.0, 2.5]], true),
            // they are 2e-5 apart
            ([[5.0, 5.0, 2.99999], [11.0, 6.0, 2.99999]], true),
            // the second meets the other hole's wall, by its side and at its corner
            ([[5.0, 5.0, 2.5], [11.0, 6.0, 3.75]], false),
            // it goes round the first ring whole
            ([[5.0, 5.0, 2.5], [9.0, 9.0, 8.0]], false),
            // it lies beside its hole
            ([[5.0, 5.0, 2.5], [11.0, 14.0, 2.5]], false),
            // it is smaller than its hole
            ([[5.0, 5.0, 2.5], [11.0, 6.0, 1.5]], false),
            // it leaves the face
            ([[5.0, 5.0, 2.5], [17.0, 6.0, 3.5]], false),
        ] {
            let own = holed(20.0, &[a, b]);
            // one cavity face for each: where they meet no body has both
            let cavities = grown.map(|g| holed(25.0, &[g]));
            let mut top = cavities[0].clone();
            let second = hole_at(&cavities[1], grown[1]);
            top.loops.push(cavities[1].loops[second].clone());
            let mut rings = [
                Ring {
                    own: hole_at(&own, a),
                    cavity: hole_at(&cavities[0], grown[0]),
                },
                Ring {
                    own: hole_at(&own, b),
                    cavity: top.loops.len() - 1,
                },
            ];
            for _ in 0..2 {
                let run = |limit: u64| {
                    let mut look = Budget::new(limit);
                    let said = rings_stand(&own, &top, &rings, &mut look, &Stop::new());
                    (said, limit - look.remaining())
                };
                let (said, work) = run(1_000_000);
                assert_eq!(said.unwrap(), stands, "{grown:?}");
                assert_eq!(run(work).0.unwrap(), stands, "{grown:?}");
                for short in [0, 1, work / 2, work - 1] {
                    assert!(matches!(run(short).0, Err(OffsetError::Exhausted)));
                }
                let stop = Stop::new();
                stop.set();
                let said = rings_stand(&own, &top, &rings, &mut Budget::unlimited(), &stop);
                assert!(matches!(said, Err(OffsetError::Stopped)));
                rings.reverse();
            }
        }
    }

    /// A ring that goes round another hole too, one that leaves no ring of its own, is not taken.
    #[test]
    fn a_ring_round_a_hole_without_one_is_not_taken() {
        let (a, b) = ([5.0, 5.0, 2.0], [11.0, 6.0, 2.0]);
        let own = holed(20.0, &[a, b]);
        for (grown, stands) in [([5.0, 5.0, 2.5], true), ([9.0, 9.0, 7.0], false)] {
            let top = holed(25.0, &[grown]);
            let ring = Ring {
                own: hole_at(&own, a),
                cavity: hole_at(&top, grown),
            };
            let look = &mut Budget::unlimited();
            let said = rings_stand(&own, &top, &[ring], look, &Stop::new());
            assert_eq!(said.unwrap(), stands, "{grown:?}");
        }
    }

    /// The rings of `n` holes written: what was paid, or why it ended, where the stop is set after
    /// `stops` payments; and how many loops and how much of the plate each ring's record holds.
    fn written(n: u32, grant: u64, stops: usize) -> (Result<u64, OffsetError>, Vec<usize>) {
        let row = |h: f64| -> Vec<[f64; 3]> {
            (0..n)
                .map(|i| [-18.0 + 36.0 * f64::from(i) / f64::from(n), 0.0, h])
                .collect()
        };
        let ((body, foot), (cavity, same)) = (plate(20.0, &row(0.1)), plate(20.0, &row(0.15)));
        assert_eq!(foot, same);
        let rings: Vec<Ring> = (1..=n as usize)
            .map(|i| Ring { own: i, cavity: i })
            .collect();
        let rims = BTreeMap::from([(foot, Rim::Whole(rings.clone()))]);
        let (said, pair) = (Changes::default(), pair(&body).unwrap());
        let mut draft = body.edit();
        let copies = inward(&mut draft, &body, (&cavity, &said), &rims, pair).unwrap();
        let (mut look, stop, mut asked) = (Budget::new(grant), Stop::new(), 0);
        let pays = &mut |n: usize| {
            asked += 1;
            if asked > stops {
                stop.set();
            }
            pay(&mut look, n, &stop)
        };
        let bodies = (&body, &cavity);
        let made = write_rings(&mut draft, foot, &rings, bodies, &copies.edges, pays);
        let loops = (made.iter().flatten())
            .map(|&f| draft.face(f).unwrap().record().loops.len())
            .collect();
        (made.map(|_| look.used()), loops)
    }

    /// Each ring is written for what it is and not for the whole opening: four times the holes cost four
    /// times as much. What is paid is enough, one unit less is not, and a stop on the way ends it.
    #[test]
    fn rings_are_written_one_by_one_and_paid_for() {
        let (few, loops) = written(16, u64::MAX, usize::MAX);
        let few = few.unwrap();
        assert_eq!(loops, [2; 16]);
        let (many, loops) = written(64, u64::MAX, usize::MAX);
        let many = many.unwrap();
        assert_eq!(loops, [2; 64]);
        assert!(many > 3 * few && many < 5 * few, "{few}, {many}");
        assert_eq!(written(16, few, usize::MAX).0.unwrap(), few);
        for short in [0, few / 2, few - 1] {
            let said = written(16, short, usize::MAX).0;
            assert!(matches!(said, Err(OffsetError::Exhausted)), "{said:?}");
        }
        // 17 loops and 68 edges of the opening come first: the last stops fall among the rings
        for stops in [0, 20, 86, 100] {
            let said = written(16, u64::MAX, stops).0;
            assert!(matches!(said, Err(OffsetError::Stopped)), "{said:?}");
        }
    }

    /// A row of holes apart from each other costs no more than the square of its length, each hole being
    /// held against every loop of the face: four times the holes, at most sixteen times the work.
    #[test]
    fn many_rings_cost_what_they_are() {
        let work = |n: u32| {
            let row = |h: f64| -> Vec<[f64; 3]> {
                (0..n)
                    .map(|i| [-18.0 + 36.0 * f64::from(i) / f64::from(n), 0.0, h])
                    .collect()
            };
            let (own, top) = (holed(20.0, &row(0.1)), holed(20.0, &row(0.15)));
            let rings: Vec<Ring> = (1..own.loops.len())
                .map(|i| Ring { own: i, cavity: i })
                .collect();
            let mut look = Budget::new(u64::MAX);
            assert!(rings_stand(&own, &top, &rings, &mut look, &Stop::new()).unwrap());
            look.used()
        };
        let (few, many) = (work(16), work(64));
        assert!(many <= 16 * few, "{few}, {many}");
    }

    /// The box from `low` to `high`.
    fn boxed(low: [f64; 3], high: [f64; 3], cx: &mut Cx<'_>) -> Brep {
        let at = Frame::new(Point3::new(low[0], low[1], low[2]), Vec3::Z, Vec3::X).unwrap();
        let size = [0, 1, 2].map(|i| Length::from_mm(high[i] - low[i]));
        scx_make::block(&at, size, cx).unwrap().body
    }

    /// `body`, a block with its top at 10, with that split along each `x = a` and each `y = b`.
    fn tiled(body: &Brep, x: &[f64], y: &[f64], cx: &mut Cx<'_>) -> Brep {
        let cuts = x
            .iter()
            .map(|&a| (Point3::new(a, 0.0, 0.0), Vec3::X, Vec3::Y))
            .chain(
                y.iter()
                    .map(|&b| (Point3::new(0.0, b, 0.0), Vec3::Y, Vec3::X)),
            );
        let mut tiles = body.clone();
        for (o, z, along) in cuts {
            let plane = Surface::Plane(scx_surface::Plane::new(Frame::new(o, z, along).unwrap()));
            let tool = [scx_boolean::Tool::Surface(&plane)];
            tiles = scx_boolean::split_faces(&tiles, &top(&tiles), &tool, cx)
                .unwrap()
                .body;
        }
        tiles
    }

    /// The faces of a block 10 high at its top.
    fn top(b: &Brep) -> Vec<FaceId> {
        b.faces()
            .filter(|f| f.bounding_box().unwrap().min().z > 9.5)
            .map(scx_brep::Face::id)
            .collect()
    }

    /// An opening of a body whose top is in three tiles, looked for on `other`, which has no face of its id, with what
    /// `changes` says came of it: the faces of `other` stated to be it, and the work.
    fn landed_on(
        body: &Brep,
        other: &Brep,
        pieces: &[FaceId],
        plain: PlainCx,
    ) -> Result<(Vec<FaceId>, u64), OffsetError> {
        landed_from(*top(body).iter().max().unwrap(), body, other, pieces, plain)
    }

    /// [`landed_on`] of the opening `o`.
    fn landed_from(
        o: FaceId,
        body: &Brep,
        other: &Brep,
        pieces: &[FaceId],
        mut plain: PlainCx,
    ) -> Result<(Vec<FaceId>, u64), OffsetError> {
        assert!(other.face(o).is_none());
        let mut changes = Changes::default();
        changes.faces.removed.push(o);
        if !pieces.is_empty() {
            changes.faces.split.push(scx_brep::Split {
                from: o,
                pieces: pieces.to_vec(),
            });
        }
        let other = Done::new(other.clone(), changes, Report::empty(0));
        let doc = Document::default();
        let opened = BTreeSet::from([o]);
        let (into, work) = joined_into(body, (&opened, None), &other, &mut plain.cx(&doc))?;
        assert!(into.iter().all(|&(mine, _)| mine == o));
        Ok((into.into_iter().map(|(_, its)| its).collect(), work))
    }

    /// An opening the offset split in two lands on both pieces, whichever is listed first; one a zone farther off is none
    /// of it.
    #[test]
    fn an_opening_split_in_two_is_stated_of_both_pieces() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let block = boxed([0.0; 3], [30.0, 30.0, 10.0], cx);
        let body = tiled(&block, &[10.0, 20.0], &[], cx);
        for (down, stated) in [(1e-5, true), (2e-5, false)] {
            let block = boxed([0.0; 3], [30.0, 30.0, 10.0 - down], cx);
            let other = tiled(&block, &[], &[15.0], cx);
            let pieces = top(&other);
            assert_eq!(pieces.len(), 2);
            for pieces in [[pieces[0], pieces[1]], [pieces[1], pieces[0]]] {
                let (mut into, _) = landed_on(&body, &other, &pieces, PlainCx::new()).unwrap();
                into.sort_unstable();
                let want = if stated { top(&other) } else { Vec::new() };
                assert_eq!(into, want, "{down}");
            }
        }
    }

    /// An opening no face names is the wall over a place in it, also where the wall is moved along its plane, and 4 m out.
    /// Nothing is stated where the wall is moved off the place, lies farther than one place is wide, or faces the
    /// other way.
    #[test]
    fn an_opening_no_face_names_is_the_wall_over_it() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        // how the offset's block is moved along x and y, and how far its top is under the opening
        let up = |out: [f64; 3], low: [f64; 3], high: [f64; 3], cx: &mut Cx<'_>| {
            let at = |p: [f64; 3]| [0, 1, 2].map(|i| out[i] + p[i]);
            boxed(at(low), at(high), cx)
        };
        for out in [[0.0; 3], [2300.0, -2300.0, 0.0]] {
            let block = up(out, [0.0; 3], [30.0, 30.0, 10.0], cx);
            let body = tiled(&block, &[out[0] + 10.0, out[0] + 20.0], &[], cx);
            for (along, down, stated) in [
                ([0.0, 0.0], 1e-5, true),
                ([4.0, -3.0], 1e-5, true),
                ([-4.0, 3.0], 0.9e-5, true),
                ([100.0, 0.0], 1e-5, false),
                ([0.0, 100.0], 1e-5, false),
                ([4.0, -3.0], 2e-5, false),
            ] {
                let [x, y] = along;
                let high = [x + 30.0, y + 30.0, 10.0 - down];
                let other = up(out, [x, y, 0.0], high, cx);
                let (into, work) = landed_on(&body, &other, &[], PlainCx::new()).unwrap();
                let want = if stated { top(&other) } else { Vec::new() };
                assert_eq!(into, want, "{out:?} {along:?} {down}");
                // the exact grant, and no smaller one
                let again = |n| landed_on(&body, &other, &[], PlainCx::with_budget(n));
                assert_eq!(again(work).unwrap(), (into, work));
                for less in 0..work {
                    assert!(matches!(again(less), Err(OffsetError::Exhausted)), "{less}");
                }
            }
            let over = up(out, [0.0, 0.0, 10.0 + 1e-5], [30.0, 30.0, 20.0], cx);
            let (into, _) = landed_on(&body, &over, &[], PlainCx::new()).unwrap();
            assert!(into.is_empty(), "a wall that faces the other way");
        }
    }

    /// The same on nets, turned and 70 out, where the coordinates round: the wall is found by its name and over the
    /// place. A wall that leans by 1e-8 passes the opening 1e-5 off at one place and farther at its ends: not stated.
    #[test]
    fn an_opening_lands_on_a_net_as_on_a_plane() {
        use scx_num::math::Affine;
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let moved = |b: &Brep, by: &Affine, nets: bool| {
            let mut d = b.edit();
            d.transform(by, &doc).unwrap();
            let b = d.finish(&doc).unwrap().0;
            if !nets {
                return b;
            }
            let mut d = b.edit();
            for f in b.faces() {
                let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
                d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
            }
            d.finish(&doc).unwrap().0
        };
        let turn = Affine::from_axes(
            Vec3::new(3.0, 6.0, 2.0) / 7.0,
            Vec3::new(-6.0, 2.0, 3.0) / 7.0,
            Vec3::new(2.0, -3.0, 6.0) / 7.0,
            Point3::new(70.0, -40.0, 25.0),
        );
        // about the y axis, through a place at the top's height
        let (lean, h) = (1e-8, 10.0);
        let leans = Affine::from_axes(
            Vec3::new(1.0, 0.0, -lean),
            Vec3::Y,
            Vec3::new(lean, 0.0, 1.0),
            Point3::new(-lean * h, 0.0, lean * 15.0),
        );
        let block = boxed([0.0; 3], [30.0, 30.0, h], cx);
        let body = tiled(&block, &[10.0, 20.0], &[], cx);
        let other = boxed([0.0; 3], [30.0, 30.0, h - 1e-5], cx);
        let wall = top(&other);
        let o = *top(&body).iter().max().unwrap();
        for nets in [false, true] {
            let body = moved(&body, &turn, nets);
            for (lean, stated) in [(None, true), (Some(&leans), false)] {
                let other = lean.map_or_else(|| other.clone(), |by| moved(&other, by, false));
                let other = moved(&other, &turn, nets);
                for pieces in [Vec::new(), wall.clone()] {
                    let (into, _) = landed_from(o, &body, &other, &pieces, PlainCx::new()).unwrap();
                    let want = if stated { wall.clone() } else { Vec::new() };
                    assert_eq!(into, want, "nets {nets}, leaning {}", lean.is_some());
                }
            }
        }
    }

    /// A wall with many holes is read loop by loop, each paid for: four times the holes, four times more.
    #[test]
    fn a_wall_with_many_holes_is_paid_for_by_its_loops() {
        use scx_testkit::bodies::made::{Hole, plate};
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let holed = |n: u32, high: f64| {
            let holes: Vec<Hole> = (0..n)
                .map(|k| Hole {
                    centre: [2.0 + 4.0 * f64::from(k), 2.0],
                    radius: 1.0,
                })
                .collect();
            let high = Length::from_mm(high);
            let made = plate(&Frame::WORLD, [300.0, 30.0], high, &holes, &doc);
            made.unwrap().body
        };
        let body = tiled(&holed(72, 10.0), &[], &[15.0], cx);
        let work = [0, 16, 64].map(|n| {
            let other = holed(n, 10.0 - 1e-5);
            let (into, work) = landed_on(&body, &other, &[], PlainCx::new()).unwrap();
            assert_eq!(into, top(&other), "{n}");
            work
        });
        assert!(work[1] >= work[0] + 3 * 16, "{work:?}");
        assert!(
            work[2] - work[0] <= 4 * (work[1] - work[0]) + 64,
            "{work:?}"
        );
        assert!(work[2] - work[0] >= 3 * (work[1] - work[0]), "{work:?}");
    }

    /// A block of 30 x 30 x 10 with its top in nine tiles, one asked open. Where the result holds
    /// the top as one face, that tile was left whole, the middle one too, which has no edge of
    /// its own there. Where the tile is gone with every other one in place, or a rim is left in
    /// it, it was opened. The same with the middle tiles one and a half zones wide, every point of
    /// which is within a zone of their long edges.
    #[test]
    fn a_tile_left_whole_among_others_not_asked_open_is_seen() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let body = boxed([0.0; 3], [30.0, 30.0, 10.0], cx);
        let wide = 1.5 * body.resolution().zone().mm();
        for x in [[10.0, 20.0], [10.0, 10.0 + wide]] {
            let y = [10.0, 20.0];
            let tiles = tiled(&body, &x, &y, cx);
            let all = top(&tiles);
            assert_eq!(all.len(), 9);
            for &tile in &all {
                let closed = shell(&body, &[], mm(-1.0), Join::Extend, cx).unwrap();
                assert_eq!(
                    unopened(&tiles, &[tile], &closed, &mut Budget::unlimited(), cx).unwrap(),
                    [(tile, Left::Whole)]
                );
                lost(&tiles, tile, &body, cx);
                // Opened by a cut the tile's own size, which leaves no edge but the tiles', and
                // by a smaller one, which leaves a rim in it.
                let mid = tiles.face(tile).unwrap().inner_point().unwrap();
                let sides = |cuts: [f64; 2], at: f64| {
                    let all = [0.0, cuts[0], cuts[1], 30.0];
                    let i = all.iter().rposition(|&a| a < at).unwrap();
                    [all[i], all[i + 1]]
                };
                let ([x0, x1], [y0, y1]) = (sides(x, mid.x), sides(y, mid.y));
                for inset in [0.0, 2.0] {
                    if x1 - x0 < 5.0 && inset > 0.0 {
                        continue;
                    }
                    let pocket = boxed(
                        [x0 + inset, y0 + inset, 5.0],
                        [x1 - inset, y1 - inset, 10.0],
                        cx,
                    );
                    let cut = boolean(&body, &pocket, BooleanOp::Subtract, cx)
                        .unwrap()
                        .body;
                    let mut opened = shell(&body, &[], mm(-1.0), Join::Extend, cx).unwrap();
                    opened.body = cut;
                    assert_eq!(
                        unopened(&tiles, &[tile], &opened, &mut Budget::unlimited(), cx).unwrap(),
                        [],
                        "{x0}..{x1}, {y0}..{y1}, inset {inset}"
                    );
                }
            }
        }
    }

    /// A tile left whole in pieces is left whole, though the line between two of them runs through
    /// the point first tried; where every point tried is on such a line, it is not known.
    #[test]
    fn a_tile_left_whole_in_pieces_is_seen_at_another_point() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let body = boxed([0.0; 3], [30.0, 30.0, 10.0], cx);
        let tiles = tiled(&body, &[10.0, 20.0], &[10.0, 20.0], cx);
        let on = |b: &Brep, p: Point3| {
            let faces: Vec<_> = top(b).iter().map(|&f| b.face(f).unwrap()).collect();
            on_faces(
                b,
                &faces,
                p,
                &mut Budget::unlimited(),
                &PlainCx::new().cx(&doc),
            )
        };
        let tile = top(&tiles)
            .into_iter()
            .find(|&f| {
                let p = tiles.face(f).unwrap().inner_point().unwrap();
                (10.0..20.0).contains(&p.x) && (10.0..20.0).contains(&p.y)
            })
            .unwrap();
        let first = tiles.face(tile).unwrap().inner_point().unwrap();
        let mut closed = shell(&body, &[], Length::from_mm(-1.0), Join::Extend, cx).unwrap();
        for (x, y, left) in [
            (&[first.x][..], &[][..], Left::Whole),
            (&[][..], &[first.y][..], Left::Whole),
            (&[15.0][..], &[15.0][..], Left::Unknown),
        ] {
            let pieces = tiled(&body, x, y, cx);
            if left == Left::Whole {
                assert_eq!(on(&pieces, first), None);
            }
            closed.body = pieces;
            assert_eq!(
                unopened(&tiles, &[tile], &closed, &mut Budget::unlimited(), cx).unwrap(),
                [(tile, left)]
            );
        }
        // Off the block, on its top, and on its top's edge.
        assert_eq!(on(&body, Point3::new(-1.0, 5.0, 10.0)), Some(false));
        assert_eq!(on(&body, Point3::new(5e-6, 5.0, 10.0)), Some(true));
        assert_eq!(on(&body, Point3::new(-5e-6, 5.0, 10.0)), Some(false));
        assert_eq!(on(&body, Point3::new(0.0, 5.0, 10.0)), None);
    }

    /// Behind a tile one and a half zones wide, the wall its neighbours were to have there too
    /// is this tile's where it stands behind it, and not where it stops at the tile's own sides.
    #[test]
    fn a_neighbours_wall_that_ends_at_a_narrow_tile_is_not_that_tile_s() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let body = boxed([0.0; 3], [30.0, 30.0, 10.0], cx);
        let x = [10.0, 10.0 + 1.5 * body.resolution().zone().mm()];
        let tiles = tiled(&body, &x, &[10.0, 20.0], cx);
        let tile = top(&tiles)
            .into_iter()
            .find(|&f| {
                let p = tiles.face(f).unwrap().inner_point().unwrap();
                (x[0]..x[1]).contains(&p.x) && (10.0..20.0).contains(&p.y)
            })
            .unwrap();
        let closed = shell(&body, &[], Length::from_mm(-1.0), Join::Extend, cx)
            .unwrap()
            .body;
        let slot = boxed([x[0], 10.0, 8.5], [x[1], 20.0, 9.5], cx);
        let slotted = boolean(&closed, &slot, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        assert!(matches!(
            behind(
                &tiles,
                &BTreeSet::from([tile]),
                tile,
                -1.0,
                &closed,
                &mut Budget::unlimited(),
                cx
            )
            .unwrap(),
            Behind::Wall
        ));
        assert!(matches!(
            behind(
                &tiles,
                &BTreeSet::from([tile]),
                tile,
                -1.0,
                &slotted,
                &mut Budget::unlimited(),
                cx
            )
            .unwrap(),
            Behind::Unknown
        ));
    }

    /// The same where the face asked open is in two pieces and the result holds it as one, on
    /// lines and arcs of its own: each piece is seen left whole. On a net kept as one, no wall can
    /// be told for the face's own, so the shell is given back with the face named as not opened.
    #[test]
    fn a_split_face_left_whole_as_one_is_seen() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let frame = |o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
            let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
            Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
        };
        let body = scx_make::block(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            [mm(20.0), mm(10.0), mm(10.0)],
            cx,
        )
        .unwrap()
        .body;
        let high = |b: &Brep| -> Vec<FaceId> {
            b.faces()
                .filter(|f| f.bounding_box().unwrap().min().z > 9.0)
                .map(scx_brep::Face::id)
                .collect()
        };
        let plane = Surface::Plane(scx_surface::Plane::new(frame(
            [7.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        )));
        let split = scx_boolean::split_faces(
            &body,
            &high(&body),
            &[scx_boolean::Tool::Surface(&plane)],
            cx,
        )
        .unwrap()
        .body;
        let halves = high(&split);
        assert_eq!(halves.len(), 2);
        let closed = shell(&body, &[], mm(-1.0), Join::Extend, cx).unwrap();
        let whole = |f: &FaceId| (*f, Left::Whole);
        assert_eq!(
            unopened(&split, &halves, &closed, &mut Budget::unlimited(), cx).unwrap(),
            halves.iter().map(whole).collect::<Vec<_>>()
        );
        // One half alone: the other's edges are there too, and the line between them is gone.
        for &half in &halves {
            assert_eq!(
                unopened(&split, &[half], &closed, &mut Budget::unlimited(), cx).unwrap(),
                [whole(&half)]
            );
            lost(&split, half, &body, cx);
        }

        let top = high(&body)[0];
        let face = body.face(top).unwrap();
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        let mut draft = body.edit();
        draft.face_mut(top).unwrap().surface = Surface::Nurbs(net.into());
        draft
            .write_pcurves_fitting(top, &doc, Proofs::Prove, &mut cx.budget(), cx.stop)
            .unwrap();
        let on_net = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        // promotion off: the net stays one
        let settings = Settings::new().with_geometry_promotion_disabled(true);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let closed = shell(&on_net, &[], mm(-1.0), Join::Extend, cx).unwrap();
        let (done, covered) = declared(&on_net, &[top], -1.0, closed, cx).unwrap();
        assert_eq!(covered, [top]);
        assert!(done.report.warnings.contains(&Warning {
            entity: Entity::Face(top),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::ShellNotOpened,
            },
        }));
    }

    #[test]
    fn operands_as_and_one_operand_rewrite_merged_taken() {
        use scx_brep::{EdgeId, Merge, Operand, VertexId};

        let f0 = FaceId::from_raw(0);
        let f1 = FaceId::from_raw(1);
        let e0 = EdgeId::from_raw(0);
        let e1 = EdgeId::from_raw(1);
        let v0 = VertexId::from_raw(0);
        let v1 = VertexId::from_raw(1);
        let op = Operand::from_raw(1);

        let mut changes = Changes::default();
        changes.faces.merged.push(Merge {
            survivor: f0,
            absorbed: Vec::new(),
            taken: vec![Origin::Operand(op, Entity::Face(f1))],
        });
        changes.edges.merged.push(Merge {
            survivor: e0,
            absorbed: Vec::new(),
            taken: vec![Origin::Operand(op, Entity::Edge(e1))],
        });
        changes.vertices.merged.push(Merge {
            survivor: v0,
            absorbed: Vec::new(),
            taken: vec![Origin::Operand(op, Entity::Vertex(v1))],
        });

        let mapped = operands_as(changes.clone(), |x| vec![Origin::Offset(x)]);
        assert_eq!(
            mapped.faces.merged[0].taken,
            vec![Origin::Offset(Entity::Face(f1))]
        );
        assert_eq!(
            mapped.edges.merged[0].taken,
            vec![Origin::Offset(Entity::Edge(e1))]
        );
        assert_eq!(
            mapped.vertices.merged[0].taken,
            vec![Origin::Offset(Entity::Vertex(v1))]
        );

        let single = one_operand(changes);
        assert!(single.faces.merged.is_empty());
        assert!(single.edges.merged.is_empty());
        assert!(single.vertices.merged.is_empty());
    }
}
