// Written for solidcorex. Apache-2.0.
//! A deletion as one step of an operation that goes on with the body (row `PF13934`).
//!
//! A closed corner may run past the outline of a flat it stands on only for a moment: a round put back
//! on it, or the wall a shell leaves, cuts it away again. So the flats are not read on the body of the
//! step ([`super::eaten::near_outlines`]) but on the operation's own result ([`LeftFlats::hold`]), where
//! a corner that still runs past one is refused as a deletion by itself refuses it.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, FaceId};
use scx_curve::CurveError;
use scx_num::budget::Budget;
use scx_surface::Surface;

use super::eaten::loops_cross;
use super::{DeleteRefusal, Deleted, Distances, Flats, delete_all, delete_named, pay, planning};
use crate::error::LocalError;
use crate::loops::{flat_net, plane_frame};
use crate::replace::Work;

/// The flats a deletion left unread ([`delete_as_step`]): those beside a face that went.
#[derive(Clone, Debug, Default)]
#[must_use = "a flat whose loops cross is told by nobody else: ask `hold` on the finished body"]
pub struct LeftFlats {
    /// Each by the id it had on the body given and the one it has on the body made.
    flats: Vec<(FaceId, FaceId)>,
}

/// [`delete_picks_alone`](crate::delete_picks_alone) as a step: the flats the closed gap changes are not
/// read, and the caller owes that reading on its own finished body ([`LeftFlats::hold`]), unless it
/// reads every face's loops there anyway.
///
/// # Errors
///
/// Those of [`delete_faces`](crate::delete_faces), without [`DeleteRefusal::PastOutline`].
// perf: PF13934: a unit for each face of the body and each edge beside one that went.
pub fn delete_as_step(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<(Done<Deleted>, LeftFlats), LocalError> {
    let mut budget = cx.budget();
    let none = BTreeMap::new();
    let done = delete_named(body, faces, &none, Flats::Left, &mut budget, cx)?;
    let before = budget.used();
    let flats = beside(body, &done, &mut looking(body, &mut budget, cx));
    cx.scratch
        .note_charged(budget.used().saturating_sub(before));
    Ok((done, LeftFlats { flats: flats? }))
}

/// [`delete_picks_alone`](crate::delete_picks_alone) for an edit that goes on with the body and whose
/// own result is read whole: every face's loops, as the offsets' gate reads them. Nobody else tells of a
/// flat whose loops cross.
///
/// # Errors
///
/// Those of [`delete_as_step`].
pub fn delete_before_gate(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    let none = BTreeMap::new();
    delete_named(body, faces, &none, Flats::Left, &mut cx.budget(), cx)
}

/// [`delete_faces`](crate::delete_faces) for such an edit ([`delete_before_gate`]).
///
/// # Errors
///
/// Those of [`delete_as_step`].
pub fn delete_faces_before_gate(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    let none = BTreeMap::new();
    delete_all(body, faces, &none, Flats::Left, &mut cx.budget(), cx)
}

/// The work a reading of `body` is paid in.
fn looking<'a, 'b>(body: &'a Brep, budget: &'b mut Budget, cx: &Cx<'b>) -> Work<'a, 'b> {
    let res = body.resolution();
    let at = (res, res.xsect().mm());
    planning(body, at, budget, cx.stop, Distances::Automatic)
}

/// The flats of `body` that share an edge with a face gone from `done`, with what each became.
fn beside(
    body: &Brep,
    done: &Done<Deleted>,
    work: &mut Work<'_, '_>,
) -> Result<Vec<(FaceId, FaceId)>, LocalError> {
    let kept = done.changes.faces.kept_index(|n| pay(work, n))?;
    let mut flats = BTreeSet::new();
    for gone in body.faces() {
        pay(work, 1)?;
        if kept.of(gone.id()).next().is_some() {
            continue;
        }
        for u in gone.uses() {
            pay(work, 1)?;
            for fin in u.edge().fins() {
                let flat = body
                    .face(fin.face)
                    .is_some_and(|f| matches!(f.surface(), Surface::Plane(_) | Surface::Nurbs(_)));
                if flat {
                    flats.insert(fin.face);
                }
            }
        }
    }
    let now = |was| kept.of(was).map(move |f| (was, f));
    Ok(flats.into_iter().flat_map(now).collect())
}

impl LeftFlats {
    /// The flats by their ids on the body that `changes` made of the deletion's, for a caller that goes
    /// on with that one.
    ///
    /// # Errors
    ///
    /// The stop and a spent budget.
    pub fn through(mut self, changes: &Changes, cx: &mut Cx<'_>) -> Result<Self, LocalError> {
        let mut budget = cx.budget();
        let pay = |n: usize| {
            cx.stop.check().map_err(|_| LocalError::Stopped)?;
            budget.charge(n as u64).map_err(CurveError::Exhausted)?;
            Ok::<(), LocalError>(())
        };
        let kept = changes.faces.kept_index(pay);
        cx.scratch.note_charged(budget.used());
        let kept = kept?;
        let now = |(was, then)| kept.of(then).map(move |f| (was, f));
        self.flats = self.flats.into_iter().flat_map(now).collect();
        Ok(self)
    }

    /// The flats by their ids on the body given to the deletion, for a caller whose changes run from that
    /// one.
    pub fn from_start(mut self) -> Self {
        for (was, then) in &mut self.flats {
            *then = *was;
        }
        self
    }

    /// These flats and those of a later step, both by their ids on the later step's body.
    pub fn and(mut self, later: Self) -> Self {
        self.flats.extend(later.flats);
        self
    }

    /// That no flat left unread has loops that cross on `made`, the caller's finished body, which
    /// `changes` made of the deletion's.
    ///
    /// # Errors
    ///
    /// [`DeleteRefusal::PastOutline`] with the flat, by its id on the body the deletion was given; the stop and
    /// a spent budget as such.
    // perf: PF13934: the changes' entries, and the loops of each flat beside a face that went.
    pub fn hold(&self, made: &Brep, changes: &Changes, cx: &mut Cx<'_>) -> Result<(), LocalError> {
        let mut budget = cx.budget();
        let past = self.past(changes, &mut looking(made, &mut budget, cx));
        cx.scratch.note_charged(budget.used());
        match past? {
            Some(face) => Err(DeleteRefusal::PastOutline { face }.into()),
            None => Ok(()),
        }
    }

    /// The first of the flats whose loops cross on the body `work` reads.
    fn past(
        &self,
        changes: &Changes,
        work: &mut Work<'_, '_>,
    ) -> Result<Option<FaceId>, LocalError> {
        let (made, tol) = (work.body, work.tol);
        let kept = changes.faces.kept_index(|n| pay(work, n))?;
        for &(was, then) in &self.flats {
            pay(work, 1)?;
            for f in kept.of(then) {
                let Some(face) = made.face(f) else { continue };
                if let Surface::Nurbs(net) = face.surface() {
                    pay(work, net.points().points().len())?;
                }
                let flat = plane_frame(face).is_some() || flat_net(face.surface(), tol).is_some();
                if flat && loops_cross(work, made, f)? {
                    return Ok(Some(was));
                }
            }
        }
        Ok(None)
    }
}
