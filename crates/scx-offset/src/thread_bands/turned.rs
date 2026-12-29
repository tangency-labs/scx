// Written for solidcorex. Apache-2.0.
//! A thread that runs out through both ends of its rod or hole and whose land the wall takes whole
//! (row `PF11388`).
//!
//! Once the grown groove is at least a pitch wide at every radius it reaches, from the moved floor to
//! the moved crest, its turns together are the whole ring between the two and nothing of the cavity
//! is left there. A body with that ring turned off (a rod) or filled with nothing (a hole bored out
//! to the groove's floor) has the same cavity, by the identity of `crate::features`: the ring less
//! the groove is the land, and what the wall leaves of the land is nothing. So the cavity is made of
//! that body, which has no thread, and cut from the body as it is.
//!
//! **Where.** The thread's faces are flooded from its two flanks over every edge. They must be
//! flanks and cylinders of two radii about its axis, and end on flat faces square to the axis alone, each
//! looking away from the thread. A groove that stops short, a chamfer or a hole across the thread has
//! another face there. A thread that ends on a flange or a floor has solid past its end, which no turn
//! of the groove comes near from that side, so some of the land's root may stay. Those threads are not
//! turned off.
//!
//! **Land gone at some radii only**, proved, on such a rod: refused here by its name. The bands would
//! need the groove deleted, and between two flat ends its gap doesn't close. So is a thread of several
//! starts, a rod's or a hole's, once two of its flanks meet.
//!
//! **What is proved of which radii.** The two flanks' reading says its answer of a range of radii
//! ([`Meeting::radii`](super::Meeting)), at the wall it was made for. The ring is cut only where that range
//! holds every cylinder of the thread, moved by that wall, with how far each stands off the screw's axis.
//!
//! **A smaller wall** tells it too. What a wall leaves of a body lies in what a smaller one leaves, so
//! land gone at a smaller wall is gone at this one. Where the widths are not enclosed at the wall itself,
//! as deep in towards the axis, eighths of it are read, the largest first.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EntityChanges, Face, FaceId};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_surface::{Cylinder, Surface};

use super::{
    Halted, Land, Meeting, Work, flank_faces, flanks_meet, halted, off_axis, solid_in_front,
};
use crate::error::OffsetError;
use crate::join::Offset;
use crate::shell::solid_boolean;

/// The parts of a wall at which a thread is read where it isn't at the whole of it (module docs, **A
/// smaller wall**).
const PARTS: u8 = 8;

/// A thread's faces, and the ring they lie in.
struct Through {
    faces: BTreeSet<FaceId>,
    /// At the low end of the axis.
    frame: Frame,
    radii: [f64; 2],
    length: f64,
    /// Whether it is on the outside of a rod.
    outside: bool,
    /// Whether it is of one start.
    one: bool,
    /// Its cylinders.
    round: Vec<Cylinder>,
}

impl Through {
    /// The thread of the flanks `met`, one or more starts of it, `all` the flanks of the body (module
    /// docs, **Where**). A unit for each fin of each edge of its faces, once, and for each end.
    fn of(
        body: &Brep,
        met: &Meeting,
        all: &BTreeSet<FaceId>,
        work: &mut Work<'_>,
    ) -> Result<Option<Self>, Halted> {
        let mut faces: BTreeSet<FaceId> = met.flanks.into();
        let mut next: Vec<FaceId> = met.flanks.to_vec();
        let mut round: Vec<Cylinder> = Vec::new();
        let mut hollow: Vec<bool> = Vec::new();
        let mut flats: BTreeMap<FaceId, (Frame, f64)> = BTreeMap::new();
        let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
        while let Some(f) = next.pop() {
            let Some(face) = body.face(f) else {
                return Ok(None);
            };
            for u in face.uses() {
                work.pay(1)?;
                if !edges.insert(u.edge().id()) {
                    continue;
                }
                for x in u.edge().fins() {
                    work.pay(1)?;
                    if faces.contains(&x.face) || flats.contains_key(&x.face) {
                        continue;
                    }
                    let Some(other) = body.face(x.face) else {
                        return Ok(None);
                    };
                    match other.surface() {
                        Surface::Plane(p) => {
                            let Some(front) = solid_in_front(other) else {
                                return Ok(None);
                            };
                            let out = if front { -1.0 } else { 1.0 };
                            flats.insert(x.face, (*p.frame(), out));
                            continue;
                        }
                        Surface::Cylinder(c) => {
                            round.push(*c);
                            hollow.push(crate::features::hollow_round(other));
                        }
                        _ if all.contains(&x.face) => {}
                        _ => return Ok(None),
                    }
                    faces.insert(x.face);
                    next.push(x.face);
                }
            }
        }
        work.pay((flats.len() + round.len() + faces.len()) as u64)?;
        let zone = body.resolution().zone().mm();
        Ok(Self::ring(zone, round, &hollow, &flats).map(|ring| Self {
            one: faces.intersection(all).count() == 2,
            faces,
            ..ring
        }))
    }

    /// The ring between the cylinders `round`, all of a rod or all of a hole, and the ends `flats`.
    fn ring(
        zone: f64,
        round: Vec<Cylinder>,
        hollow: &[bool],
        flats: &BTreeMap<FaceId, (Frame, f64)>,
    ) -> Option<Self> {
        let frame = *round.first()?.frame();
        let z = frame.z().as_vec();
        let outside = !hollow.first()?;
        if hollow.contains(&outside) {
            return None;
        }
        for c in &round {
            let to = c.frame().origin() - frame.origin();
            if c.frame().z().as_vec().cross(z).length() > 1.0e-9
                || (to - z * to.dot(z)).length() > zone
            {
                return None;
            }
        }
        // each end's height and whether it looks up the axis
        let mut ends = Vec::new();
        for (flat, out) in flats.values() {
            let normal = flat.z().as_vec() * *out;
            if normal.cross(z).length() > 1.0e-9 {
                return None;
            }
            ends.push(((flat.origin() - frame.origin()).dot(z), normal.dot(z) > 0.0));
        }
        let heights: Vec<f64> = ends.iter().map(|e| e.0).collect();
        let radii: Vec<f64> = round.iter().map(|c| c.radius().mm()).collect();
        let ([low, high], [from, to]) = (two(&radii, zone)?, two(&heights, zone)?);
        if ends.iter().any(|&(at, up)| up != (at - from > zone)) {
            return None;
        }
        Some(Self {
            frame: Frame::new(frame.origin() + z * from, z, frame.x().as_vec())?,
            radii: [low, high],
            length: to - from,
            outside,
            one: false,
            faces: BTreeSet::new(),
            round,
        })
    }

    /// Whether what `met` says at the inward wall `wall` (negative) is said at every radius of this
    /// thread's cylinders, moved by it.
    fn covered(&self, met: &Meeting, wall: f64, zone: f64) -> bool {
        let by = if self.outside { wall } else { -wall };
        self.round.iter().all(|c| {
            let r = c.radius().mm() + by;
            off_axis(&met.line, c, zone)
                .is_some_and(|off| met.radii[0] <= r - off && r + off <= met.radii[1])
        })
    }
}

/// The two values `of` holds, each within `zone`.
fn two(of: &[f64], zone: f64) -> Option<[f64; 2]> {
    let ends = (of.iter()).fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], &x| {
        [a.min(x), b.max(x)]
    });
    let at_one = |x: &f64| (x - ends[0]).abs() <= zone || (x - ends[1]).abs() <= zone;
    (ends[1] - ends[0] > zone && of.iter().all(at_one)).then_some(ends)
}

/// A body with its thread turned off ([`turned_off`]).
pub(crate) struct Plain {
    pub(crate) done: Done<Offset>,
    /// Its faces that are open.
    pub(crate) open: Vec<FaceId>,
}

/// `body` with the ring of such a thread taken off, for the cavity of its inward wall `thickness`
/// (negative) with `opened` open; `None` for any other body.
///
/// # Errors
///
/// The stop and the budget of the reading; a rod's land gone in part
/// ([`TopologyCause::ThreadFlanksMeet`](crate::error::TopologyCause)); a refusal of the Booleans
/// that turn the ring off.
pub(crate) fn turned_off(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    work: &mut Work<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Plain>, OffsetError> {
    let t = thickness.mm();
    let mut wall = t;
    let mut at = |wall: f64| {
        let moved = |f| if opened.contains(&f) { 0.0 } else { wall };
        flanks_meet(body, moved, work)
    };
    let Some(mut met) = at(t)? else {
        return Ok(None);
    };
    // perf: at most seven more readings, and only of a thread too deep in for its widths to be enclosed.
    for part in (1..PARTS).rev() {
        if met.land != Land::Unread {
            break;
        }
        let trial = t * f64::from(part) / f64::from(PARTS);
        if let Some(less) = at(trial)? {
            (met, wall) = (less, trial);
        }
    }
    if met.land == Land::Unread {
        return Ok(None);
    }
    let all = flank_faces(body, work)?;
    let Some(thread) = Through::of(body, &met, &all, work).map_err(halted)? else {
        return Ok(None);
    };
    if !opened.is_disjoint(&thread.faces) {
        return Ok(None);
    }
    if met.land == Land::InPart || !thread.one {
        // The offset would be refused so. A hole's groove of one start is a pocket, and what the bands
        // make of it is theirs; those of several starts run into each other, and are none.
        return if thread.outside || !thread.one {
            Err(met.refusal())
        } else {
            Ok(None)
        };
    }
    if !thread.covered(&met, wall, body.resolution().zone().mm()) {
        return Ok(None);
    }
    // perf: two Booleans, in place of one a band.
    let mut round = |r: f64| {
        scx_make::cylinder(
            &thread.frame,
            Length::from_mm(r),
            Length::from_mm(thread.length),
            cx,
        )
        .map_err(|e| crate::direct::feature::construction(&e))
    };
    let (inner, outer) = (round(thread.radii[0])?, round(thread.radii[1])?);
    let ring = solid_boolean(&outer.body, &inner.body, BooleanOp::Subtract, cx)
        .map_err(OffsetError::Boolean)?;
    let mut report = ring.report;
    let made = solid_boolean(body, &ring.body, BooleanOp::Subtract, cx)
        .inspect_err(|_| cx.scratch.note_unreported(report.work))
        .map_err(OffsetError::Boolean)?;
    report.extend(made.report);
    let faces = body.faces().map(Face::id);
    let open = left_open(faces, &made.changes.faces, &thread.faces, opened, work)
        .inspect_err(|_| cx.scratch.note_unreported(report.work))
        .map_err(halted)?;
    let Some(open) = open else {
        cx.scratch.note_unreported(report.work);
        return Ok(None);
    };
    let changes = crate::shell::one_operand(made.changes);
    let done = Done::new(made.body, changes, report).kind();
    Ok(Some(Plain { done, open }))
}

/// What the faces `opened` became where the cut that `changes` tells of took the faces `thread` off:
/// `None` where none of those went, or another of the body's `faces` did. Nothing but the thread may
/// go: a part of the body between its turns is not the thread's.
///
/// A unit for each record of the changes, each face and each face an opening became.
fn left_open(
    faces: impl Iterator<Item = FaceId>,
    changes: &EntityChanges<FaceId>,
    thread: &BTreeSet<FaceId>,
    opened: &BTreeSet<FaceId>,
    work: &mut Work<'_>,
) -> Result<Option<Vec<FaceId>>, Halted> {
    let kept = changes.kept_index(|n| work.pay(n as u64))?;
    let mut cut = false;
    let mut open = BTreeSet::new();
    for face in faces {
        work.pay(1)?;
        let gone = kept.of(face).next().is_none();
        if thread.contains(&face) {
            cut |= gone;
        } else if gone {
            return Ok(None);
        }
        if opened.contains(&face) {
            for left in kept.of(face) {
                work.pay(1)?;
                open.insert(left);
            }
        }
    }
    Ok(cut.then(|| open.into_iter().collect()))
}

/// Whether the flanks `met` are of a thread of one start whose every radius `met` speaks of, at the wall 1.1.
#[cfg(test)]
pub(super) fn runs_through(
    body: &Brep,
    met: &Meeting,
    work: &mut Work<'_>,
) -> Result<bool, OffsetError> {
    let all = flank_faces(body, work)?;
    let through = Through::of(body, met, &all, work).map_err(halted)?;
    let zone = body.resolution().zone().mm();
    Ok(through.is_some_and(|t| t.one && t.covered(met, -1.1, zone)))
}

#[cfg(test)]
mod tests;
