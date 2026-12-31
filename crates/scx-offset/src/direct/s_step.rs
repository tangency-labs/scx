// Written for solidcorex. Apache-2.0.
//! Flats moved beside a round that runs into the next in an S, no wall between them (#3771).
//!
//! The round has no edge to be taken off to, so the move is the offset of the flats, which keeps such a
//! round on the body ([`crate::blends`]). A round picked with its flat goes with it at its radius, as one
//! that is not: moved apart both slide down the wall that opens, moved together it rolls on the next round.
//! That is what was asked only where the move is the flat's normal move and a slide of the round along its
//! own axis, which changes neither. Asked to go across its axis too, the round is not ours: the move goes
//! the general way, which puts it there or refuses.
//! Each face moved along its own normal ([`Motion::Offset`]), a round picked without the one it runs into
//! would part from that; as beside a wall, where it would part from the wall, that is refused by name.

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Face, FaceId};
use scx_local::{LocalError, Meter, Motion, MoveRefusal, Moved, edge_look};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::error::OffsetError;
use crate::join::{Join, offset_unsaid};
use crate::thin::outward_plane;

/// What [`s_step`] makes of a pick.
pub(super) enum Answer {
    /// The move, made.
    Made(Box<Done<Moved>>),
    /// It is no move of a flat beside an S: the general way.
    Other,
    /// This picked round of an S is asked to go across its axis: the general way puts it there, and what it
    /// can't is this round's to refuse ([`torn`]).
    Across(FaceId),
}

/// The error `e` of the general way for the round `r` asked across ([`Answer::Across`]): a refusal says that
/// the round would part from the one it runs into. A stop, the budget's end and a defect stay as they are.
pub(super) fn torn(r: FaceId, e: OffsetError) -> OffsetError {
    match e.kind() {
        ErrorKind::Refused | ErrorKind::Unsupported => {
            OffsetError::Local(LocalError::from(MoveRefusal::TouchesBlend {
                faces: vec![r],
            }))
        }
        _ => e,
    }
}

/// The move `by` of `faces`, flats and rounds beside them, where one of the flats rests on a round of an S;
/// [`Answer::Other`] for any other pick, and [`Answer::Across`] where a picked round is asked to go across its
/// axis too.
///
/// **Cost.** A step for each use of a picked flat and of a round beside it.
///
/// # Errors
///
/// Those of the offset; [`MoveRefusal::TouchesBlend`] for a round that would part from the one it runs into;
/// stopped or exhausted.
pub(super) fn s_step(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    cx: &mut Cx<'_>,
) -> Result<Answer, OffsetError> {
    // a turned flat makes no S
    if !matches!(by, Motion::Offset(_)) && by.translation().is_none() {
        return Ok(Answer::Other);
    }
    let mut budget = cx.budget();
    let read = crate::blends::read_in_s(body, faces.iter().copied(), &mut budget, cx)?;
    let body = read.as_ref().unwrap_or(body);
    let before = budget.used();
    let asks = asked(body, faces, by, &mut Meter::new(&mut budget, cx.stop));
    cx.scratch.note_charged(budget.used() - before);
    let asks = match asks? {
        Asked::These(asks) => asks,
        Asked::Not => return Ok(Answer::Other),
        Asked::Across(r) => return Ok(Answer::Across(r)),
    };
    let made = cx.metered(&mut budget, |cx| {
        offset_unsaid(body, &asks, Join::Extend, cx)
    })?;
    Ok(Answer::Made(Box::new(made.kind())))
}

/// The flats [`asked`] finds, each with its own way, or why it finds none.
enum Asked {
    These(Vec<(FaceId, Length)>),
    Not,
    Across(FaceId),
}

/// The flats of [`s_step`] with how far each goes out of the material.
fn asked(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    meter: &mut Meter<'_>,
) -> Result<Asked, OffsetError> {
    // how far a flat with this normal goes out of the material
    let out = |n: Vec3| match by {
        Motion::Offset(d) => Some(d),
        _ => by.translation().map(|t| Length::from_mm(n.dot(t))),
    };
    let along = matches!(by, Motion::Offset(d) if d.mm() != 0.0);
    let mut asks = Vec::new();
    let mut picked: BTreeSet<FaceId> = BTreeSet::new();
    let mut others = false;
    let round = |f: FaceId| {
        let s = body.face(f).map(Face::surface);
        matches!(s, Some(Surface::Cylinder(_) | Surface::Torus(_)))
    };
    for &f in faces {
        meter.spend(1).map_err(OffsetError::of_read)?;
        match body.face(f).and_then(outward_plane) {
            Some((_, n)) => match out(n) {
                Some(d) => asks.push((f, d)),
                None => return Ok(Asked::Not),
            },
            None if round(f) => {
                picked.insert(f);
            }
            None => others = true,
        }
    }
    if along {
        for &r in &picked {
            for u in body.face(r).into_iter().flat_map(Face::uses) {
                meter
                    .spend(edge_look(u.edge()))
                    .map_err(OffsetError::of_read)?;
                for far in u.edge().fins().map(|n| n.face) {
                    if far == r || !round(far) || picked.contains(&far) {
                        continue;
                    }
                    let s = scx_local::s_joint(body, r, far, meter);
                    if s.map_err(OffsetError::of_read)?.is_some() {
                        let torn = MoveRefusal::TouchesBlend { faces: vec![r] };
                        return Err(OffsetError::Local(LocalError::from(torn)));
                    }
                }
            }
        }
    }
    // (offset, a round picked goes the general move's way)
    if others || matches!(by, Motion::Offset(_)) && !picked.is_empty() {
        return Ok(Asked::Not);
    }
    let flats: BTreeSet<FaceId> = asks.iter().map(|a| a.0).collect();
    // the rounds of an S beside a picked flat, and the pairs read
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    let mut read: BTreeSet<[FaceId; 3]> = BTreeSet::new();
    for &flat in &flats {
        let Some(face) = body.face(flat) else {
            continue;
        };
        // one walk round each round, however many edges it shares with the flat
        let mut walked: BTreeSet<FaceId> = BTreeSet::new();
        for u in face.uses() {
            meter
                .spend(edge_look(u.edge()))
                .map_err(OffsetError::of_read)?;
            for r in u.edge().fins().map(|n| n.face).filter(|&r| round(r)) {
                if !walked.insert(r) {
                    continue;
                }
                for v in body.face(r).into_iter().flat_map(Face::uses) {
                    meter
                        .spend(edge_look(v.edge()))
                        .map_err(OffsetError::of_read)?;
                    for far in v.edge().fins().map(|n| n.face) {
                        if far == r || !round(far) || !read.insert([flat, r, far]) {
                            continue;
                        }
                        let s = scx_local::s_joint(body, r, far, meter);
                        let s = s.map_err(OffsetError::of_read)?;
                        if s.is_some_and(|s| s.rests_on(face).is_some()) {
                            // (the general move answers for a round it asks elsewhere)
                            if picked.contains(&r) && across(body, r, face, by) {
                                return Ok(Asked::Across(r));
                            }
                            near.insert(r);
                        }
                    }
                }
            }
        }
    }
    let ours = !near.is_empty() && picked.is_subset(&near);
    Ok(if ours { Asked::These(asks) } else { Asked::Not })
}

/// Whether the translation `by` takes the round `r` elsewhere than the move of `flat` along its normal does:
/// what is left of it runs across the round's axis, by the resolution or more. True where that is not read.
fn across(body: &Brep, r: FaceId, flat: Face<'_>, by: Motion) -> bool {
    let axis = match body.face(r).map(Face::surface) {
        Some(Surface::Cylinder(c)) => c.frame().z().as_vec(),
        Some(Surface::Torus(t)) => t.frame().z().as_vec(),
        _ => return true,
    };
    let (Some(t), Some((_, n))) = (by.translation(), outward_plane(flat)) else {
        return true;
    };
    let left = t - n * n.dot(t);
    let off = (left - axis * axis.dot(left)).length();
    // (a move of exactly the resolution is one: row D190; the rest is the rounding of the products)
    off >= body.resolution().zone().mm() - 8.0 * f64::EPSILON * t.length()
}
