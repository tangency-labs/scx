// Written for solidcorex. Apache-2.0.
//! The thicken of a closed sheet whose record parts the space it encloses from the outside: the
//! faces of a solid with its material taken out, or a solid's faces stitched (rows `PF11421`,
//! `PF11450`; the pin's `thicken_closed` and `offset_executive::closed_thicken`).
//!
//! The record says which side of every face is the outside, so the side is read there and never
//! from a face's natural normal: the wall of a bore cut by a Boolean looks into the material, the
//! block's own faces out of it, and a mirrored block's all look in. The enclosed region filled is a
//! solid, and:
//!
//! - `Out` is its shell with the wall outward, `In` with the wall inward ([`crate::shell()`], no face
//!   open), as in the pin, so a wall that parts the cavity or opens a bore into it is built as a
//!   shell's is;
//! - `Both` is the solid grown by `out` less the solid shrunk by `inside`, as in the pin
//!   (`thicken_closed_symmetric`). The shrunk solid is the cavity of the shell inward, made by the
//!   route `In` takes, so the two never differ. A part inward no thicker than the resolution is no
//!   wall for a shell to make; there it is the solid offset inward, as the pin's always is.
//!
//! **One budget.** Every step, a read of the record too, draws on what the steps before it left,
//! and the report's work is what they took together.
//!
//! A sheet with one shell round both sides of its faces (as the makers of closed sheets write one)
//! says no such thing, and its up side stays its faces'.
//!
//! **Lineage.** The faces that stay where they were keep their ids (`Out`: the cavity's walls; `In`:
//! the outer faces); grown both ways, the outer faces do, moved. The others are offsets of the
//! sheet's.

use scx_bodyq::{BodyqError, PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, Event, Report};
use scx_brep::{Brep, Changes, FaceSide, RegionId};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::units::Length;

use crate::between::read;
use crate::by_shell::{cavities_on, cavity_solid};
use crate::direct::stage;
use crate::error::{OffsetDefect, OffsetError};
use crate::join::Join;
use crate::shell::{Shelled, offset_origins, offset_sheet, operands_as, shell};
use crate::thicken::{Thicken, Thickened};

/// What [`Trace`](scx_brep::op::Trace) hears before the shell inward of a sheet thickened both ways,
/// and before its cavities are taken out.
const HOLLOW: &str = "closed sheet: hollow";
const ROOMS: &str = "closed sheet: rooms";

/// The region a closed sheet in one piece encloses: every face lies between one shell of the outside
/// and one shell of another empty region. `None` for any other body, most at their first face. A unit
/// of `budget` for each face read, and the stop polled. `scx_brep::Draft::turn_over` asks the same
/// before it says that `Out` stays outside: the two change together.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
pub(crate) fn enclosed_region(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RegionId>, OffsetError> {
    let mut one = None;
    for f in body.faces() {
        read(budget, 1, stop)?;
        let [front, back] = [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s));
        let (out, within) = match [front, back].map(|s| s.region().is_outside()) {
            [true, false] => (front, back),
            [false, true] => (back, front),
            _ => return Ok(None),
        };
        let sides = (out.id(), within.id(), within.region().id());
        if *one.get_or_insert(sides) != sides {
            return Ok(None);
        }
    }
    let Some((_, _, region)) = one else {
        return Ok(None);
    };
    // (the region has no other shell: a sheet within this one would be left out of the solid)
    read(budget, body.shells().len(), stop)?;
    let whole = body.regions().len() == 2
        && (body.region(region)).is_some_and(|r| !r.is_solid() && r.shells().count() == 1);
    Ok(whole.then_some(region))
}

/// What the steps of one thicken draw on.
struct Balance<'a> {
    budget: &'a mut Budget,
    /// The work of `budget` the scratch has been told of.
    noted: &'a mut u64,
}

impl Balance<'_> {
    /// Runs `op` on what is left, and takes from that what it took.
    fn step<K>(
        &mut self,
        cx: &mut Cx<'_>,
        op: impl FnOnce(&mut Cx<'_>) -> Result<Done<K>, OffsetError>,
    ) -> Result<Done<K>, OffsetError> {
        read(self.budget, 0, cx.stop)?;
        let before = self.budget.used();
        let made = stage(cx, self.budget, op, |d| Some(&d.report));
        *self.noted += self.budget.used().saturating_sub(before);
        // what a step says of the body once the work has run out is no answer
        if matches!(&made, Err(e) if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported))
        {
            read(self.budget, 0, cx.stop)?;
        }
        made
    }

    /// `n` things read of a body.
    fn read(&mut self, n: usize, cx: &Cx<'_>) -> Result<(), OffsetError> {
        read(self.budget, n, cx.stop)
    }
}

/// `sheet`, which encloses `region` ([`enclosed_region`]), thickened as `how` says, on `budget`;
/// `noted` gains the work of the steps that told the scratch of it.
///
/// # Errors
///
/// Those of [`crate::shell()`] and [`offset_sheet`]; [`OffsetError::NoRoom`] (or
/// [`OffsetError::NoSolid`], where the room test shows room) for a wall inward that fills what the
/// sheet encloses; [`OffsetError::SideOnPlane`] for a point on the sheet; [`OffsetError::Exhausted`]
/// where the steps together pass the budget.
pub(crate) fn thicken_closed(
    sheet: &Brep,
    region: RegionId,
    how: Thicken,
    (budget, noted): (&mut Budget, &mut u64),
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let mut left = Balance { budget, noted };
    left.read(records(sheet), cx)?;
    let mut draft = sheet.edit();
    draft
        .region_mut(region)
        .ok_or(OffsetError::Defect(OffsetDefect::Geometry))?
        .solid = true;
    let (solid, filled) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    let [inside, out] = match how {
        Thicken::Out(t) => [None, Some(t)],
        Thicken::In(t) => [Some(t), None],
        Thicken::Both { out, inside } => [inside, out].map(|t| (t.mm() > 0.0).then_some(t)),
        Thicken::Toward { point, thickness } => {
            if !point.is_finite() {
                return Err(OffsetError::SideOnPlane { distance: f64::NAN });
            }
            // (a face its box rules out costs the search nothing, and is looked at all the same)
            left.read(solid.faces().len(), cx)?;
            match classify_point(&solid, point, left.budget, cx.stop) {
                Ok(PointClass::In(r)) if r == region => [Some(thickness), None],
                Ok(PointClass::In(_)) => [None, Some(thickness)],
                Ok(_) => return Err(OffsetError::SideOnPlane { distance: 0.0 }),
                Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
                Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
                Err(e) => return Err(OffsetError::Defect(OffsetDefect::Query(e))),
            }
        }
    };
    let (body, changes, mut report): (Brep, Changes, Report<Thickened>) = match (inside, out) {
        (Some(inside), None) => {
            let done = walled_in(&solid, inside, &mut left, cx)?;
            (done.body, done.changes, done.report.kind())
        }
        (None, Some(out)) => {
            let done = left.step(cx, |cx| shell(&solid, &[], out, Join::Extend, cx))?;
            (done.body, done.changes, done.report.kind())
        }
        (Some(inside), Some(out)) => grown_less(&solid, [inside, out], &mut left, cx)?,
        (None, None) => return Err(OffsetError::Thickness { value: 0.0 }),
    };
    let changes = filled.then(changes, &body, |o| o);
    // (the reads before the first step too: the budget is the operation's)
    report.work = left.budget.used();
    // The old wall and the new one, or the two new ones, were made apart, and no step read one
    // against the other.
    let made = Done::new(body, changes, report);
    crate::shells_meet::stand_clear(sheet, made, left.budget, cx)
}

/// How many records of `body` an edit of it copies.
fn records(body: &Brep) -> usize {
    body.faces().len() + body.edges().len() + body.vertices().len()
}

/// `solid` grown by `out` less itself shrunk by `inside` (module docs).
fn grown_less(
    solid: &Brep,
    [inside, out]: [Length; 2],
    left: &mut Balance<'_>,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Changes, Report<Thickened>), OffsetError> {
    let grown = left.step(cx, |cx| offset_sheet(solid, out, Join::Extend, cx))?;
    let mut report: Report<Thickened> = grown.report.kind();
    cx.trace.event(Event::Phase(HOLLOW));
    // the solids to take out, and what their entities were made from
    let (rooms, made_from) = if inside.mm() <= solid.resolution().zone().mm() {
        let inward = Length::from_mm(-inside.mm());
        let shrunk = left.step(cx, |cx| offset_sheet(solid, inward, Join::Extend, cx))?;
        report = report.then(shrunk.report.kind());
        cx.trace.event(Event::Phase(ROOMS));
        (vec![shrunk.body], shrunk.changes)
    } else {
        let hollow = walled_in(solid, inside, left, cx)?;
        report = report.then(hollow.report.kind());
        cx.trace.event(Event::Phase(ROOMS));
        left.read(hollow.body.regions().len(), cx)?;
        let mut rooms = Vec::new();
        for c in &cavities_on(&hollow.body, left.budget, cx.stop)? {
            left.read(records(&hollow.body), cx)?;
            rooms.push(cavity_solid(&hollow.body, c, cx)?);
        }
        (rooms, hollow.changes)
    };
    if rooms.is_empty() {
        return Err(OffsetError::Defect(OffsetDefect::Geometry));
    }
    let (mut made, mut changes) = (grown.body, grown.changes);
    // perf: one difference a cavity, of two solids whose faces do not meet
    for room in &rooms {
        let done = left.step(cx, |cx| {
            boolean(&made, room, BooleanOp::Subtract, cx).map_err(OffsetError::Boolean)
        })?;
        report = report.then(done.report.kind());
        let own = operands_as(done.changes, |x| offset_origins(&made_from, x));
        changes = changes.then(own, &done.body, |o| o);
        made = done.body;
    }
    Ok((made, changes, report))
}

/// The shell of `solid` with the wall `t` inward; a wall that leaves no cavity is refused, where a
/// solid's own shell is the solid with a warning: a sheet has no material to be left with.
fn walled_in(
    solid: &Brep,
    t: Length,
    left: &mut Balance<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let inward = Length::from_mm(-t.mm());
    let done = left.step(cx, |cx| shell(solid, &[], inward, Join::Extend, cx))?;
    if done.body.regions().len() > solid.regions().len() {
        return Ok(done);
    }
    let room = crate::room::wall_room(solid, &[], t.mm(), left.budget, cx.stop)?;
    Err(match room {
        Some(crate::room::WallRoom::NotShown { needs, deepest, .. }) => OffsetError::NoRoom {
            wall: t,
            needs: Length::from_mm(needs),
            deepest: deepest.map(Length::from_mm),
        },
        _ => OffsetError::NoSolid,
    })
}
