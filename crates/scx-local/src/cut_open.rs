// Written for solidcorex. Apache-2.0.
//! A boss cut open by a flat face moved out from under it, made whole.
//!
//! Where the walls beside a moved face lean, a hole of it (the foot of a boss on it) can come out
//! through its outline before the plane it goes to: a bevel moved out under a post whose foot
//! stands over the bevel's top edge. On that plane the face's loops cross, and the replacement
//! keeps what lies between them as the underside of an overhang ([`crate::crossing`]). That is
//! right where a side runs in under a boss. The moved face itself never stood there: moved out of
//! the material it adds the space it sweeps ([`crate::swept`]) and takes nothing, so the boss,
//! which was solid there, was cut open (PF8548; solidcore does the same); moved into it, it takes
//! the space and adds nothing.
//!
//! So the plain move is put right as [`crate::engulfed`] puts right its hollows: joined with the
//! body as it was where the faces moved out, and cut to it where they moved in. Everything else of
//! the plain move holds the body as it was, or lies in it, already. Whether it is needed is read
//! from the plain move: a piece of the moved face that faces the other way.
//!
//! perf: one Boolean of the whole body, only where there is such a piece.

use std::collections::BTreeSet;

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId};
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::draft::out_side;
use crate::error::LocalError;
use crate::motion::MoveRefusal;
use crate::plug::carried;
use crate::swept::{both, rises};
use crate::wedge::tool_faces_as;

/// The normal of the plane face `f` out of the material; `None` for any other face.
fn outward(body: &Brep, f: FaceId) -> Result<Option<Vec3>, LocalError> {
    let Some(Surface::Plane(p)) = body.face(f).map(scx_brep::Face::surface) else {
        return Ok(None);
    };
    Ok(out_side(body, f)?.map(|out| p.frame().z().as_vec() * out))
}

/// Whether a piece of the plane face `f` faces the other way than another in `done`.
fn turned<K>(body: &Brep, f: FaceId, done: &Done<K>) -> Result<bool, LocalError> {
    if body.face(f).is_none_or(|x| x.loops().len() < 2) {
        return Ok(false);
    }
    let pieces = done.changes.faces.kept(f);
    if pieces.len() < 2 {
        return Ok(false);
    }
    let mut first: Option<Vec3> = None;
    for g in pieces {
        let Some(n) = outward(&done.body, g)? else {
            continue;
        };
        if first.get_or_insert(n).dot(n) < 0.0 {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the plane face `f` moved out of the material on the way to where it is in `done`; `None`
/// where it did both, or that is not read.
fn moved_out<K>(body: &Brep, f: FaceId, done: &Done<K>) -> Result<Option<bool>, LocalError> {
    let to = done.changes.faces.kept(f).into_iter().next();
    let (Some(face), Some(to)) = (body.face(f), to.and_then(|g| done.body.face(g))) else {
        return Ok(None);
    };
    let (Surface::Plane(p), Surface::Plane(q)) = (face.surface(), to.surface()) else {
        return Ok(None);
    };
    let (Some([least, most]), Some(out)) = (rises(face, p, q), out_side(body, f)?) else {
        return Ok(None);
    };
    Ok((least * most > 0.0).then_some((least > 0.0) == (out > 0.0)))
}

/// `done`, a local edit of `body` that moved `faces`, with what it cut open of a boss on one of them
/// made whole (module docs).
///
/// # Errors
///
/// [`MoveRefusal::PassesEnd`] where the faces moved to different sides, so that neither body holds
/// the other; [`LocalError::Stopped`] when the stop flag was set, [`LocalError::Boolean`] with the
/// Boolean's refusal, and the defects of the bodies read.
pub fn without_cut_open<K>(
    body: &Brep,
    faces: &[FaceId],
    done: Done<K>,
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    let mut found = false;
    for &f in faces {
        found = found || turned(body, f, &done)?;
    }
    if !found {
        return Ok(done);
    }
    let mut ways = BTreeSet::new();
    for &f in faces {
        ways.insert(moved_out(body, f, &done)?);
    }
    let op = match (ways.pop_first().flatten(), ways.is_empty()) {
        (Some(true), true) => BooleanOp::Union,
        (Some(false), true) => BooleanOp::Intersect,
        _ => {
            return Err(MoveRefusal::PassesEnd {
                faces: faces.to_vec(),
            }
            .into());
        }
    };
    let step = both(&done.body, body, op, cx)?;
    let mut changes = step.changes;
    tool_faces_as(&mut changes, |g| carried(&done.body, &done.changes, g));
    Ok(done.then(Done::new(step.body, changes, step.report.kind())))
}
