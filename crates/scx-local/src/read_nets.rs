// Written for solidcorex. Apache-2.0.
//! Procedural faces put on their nets for a face-by-face edit, and back after it (rows `PF1050`,
//! `PF8753`; the pin's `OffsetExecutive::replace_implicit_offsets`, which its offset and its
//! `transform_face` both run first).
//!
//! The edits meet NURBS and closed-form surfaces, never a procedural definition. A face to be met
//! whose surface is a procedural sweep, revolution, extrusion, surface in a volume, offset or
//! draft wall is put on its net (the definition's NURBS image, [`Procedural::net_over`] over the
//! face's `uv` box: the same `uv`, so its pcurves stand) and the edit is made on that body, as the
//! pin's B-spline subclasses are their nets. Which faces are read is the caller's: `scx-offset`
//! reads the faces asked and those beside them, a face's move only those beside it.
//!
//! **Which nets.** Only a net whose certificate came within its aim ([`NetProof::Certified`]),
//! but for one the caller takes on its estimate ([`Pick::estimated`]).
//!
//! **After.** A kept face whose net is the definition's closed form (a revolution or an
//! extrusion of a line or conic, a screw with no approximation: the net is the definition to
//! the rounding of its control data) is put back on its procedural surface, unless the edit took the
//! face past the end of what that surface is defined over (row `PF12664`, [`runs_past`]): it keeps
//! the net, which was carried on and is as exact there. A fitted net (a
//! sweep along a path, a screw's approximation, a surface in a volume, an offset, a draft
//! wall) is within [`Procedural::bound`] of the definition, not on it: the face keeps the net,
//! as the pin's B-spline does, and the operation owes [`Owed::FitNetRead`] (the proof that the
//! result's faces on such a net lie within the resolution of the definition the caller made).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, Entity, FaceId, FinishCause};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_surface::{Definition, Motion, NetProof, Procedural, Surface};

use crate::{LocalDefect, LocalError};

/// A face to read on its net.
#[derive(Debug, Clone, Copy)]
pub struct Pick {
    /// The face; one not on a procedural surface is left as it is.
    pub face: FaceId,
    /// Whether a net with no certificate is taken on its sampled bound, owing as a fitted one
    /// does (a chamfer held along its faces' sections, row `PF1992`).
    pub estimated: bool,
}

/// A body with procedural faces put on their nets, and what to put back.
#[derive(Debug)]
pub struct Read {
    /// The body read, every id kept.
    pub body: Brep,
    /// Each face read, with its own surface.
    pub own: BTreeMap<FaceId, Surface>,
    /// The faces read on fitted nets, which keep them; the others' nets are their definitions'
    /// closed forms, and they are put back on their own surfaces.
    fitted: BTreeSet<FaceId>,
    /// The read's changes: surfaces replaced, every id kept.
    changes: Changes,
}

/// Whether `p`'s net is a fit of its definition rather than its closed form.
fn fitted(p: &Procedural) -> bool {
    match p.definition() {
        Definition::Revolution(_) | Definition::Extrusion(_) | Definition::Blend(_) => false,
        Definition::Sweep(s) => match s.motion() {
            Motion::Screw(screw) => screw.approx() > 0.0,
            // A path's sweep, and any motion added later: a fit.
            _ => true,
        },
        _ => true,
    }
}

/// Whether `face`, an edit of a face on `own`'s net, runs past a side of what `own` is defined over
/// (a barrel's wall whose end was moved out: the arc turned ends where it was drawn). By more than
/// the extent is read to ([`scx_brep::Face::uv_enclosure_within`], a thousandth of [`READ`]): a side
/// that stayed is the domain's own, to its rounding.
///
/// The work charged is the extent's search, a cell a unit.
///
/// # Errors
///
/// [`CurveError::Exhausted`] and [`CurveError::Stopped`] from `budget` and `stop`.
fn runs_past(
    own: &Surface,
    face: scx_brep::Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CurveError> {
    /// Of the greater of 1 and the domain's largest parameter.
    const READ: f64 = 1e-9;
    let Some(over) = face.uv_enclosure_within(budget, stop)? else {
        return Ok(false);
    };
    let past = |d: ParamDomain, e: Extent1d| match d {
        ParamDomain::Bounded(b) => {
            let read = READ * b.min().abs().max(b.max().abs()).max(1.0);
            e.min() < b.min() - read || e.max() > b.max() + read
        }
        _ => false,
    };
    let d = own.domain();
    Ok(past(d.u, over.x_interval()) || past(d.v, over.y_interval()))
}

/// `picks` put on their nets; `None` where none is on a procedural surface, or one has a net that
/// does not cover its face or is unproven (the edit then refuses it by name).
///
/// # Errors
///
/// Why the body with the nets did not finish.
pub fn read(
    body: &Brep,
    picks: impl IntoIterator<Item = Pick>,
    cx: &Cx<'_>,
) -> Result<Option<Read>, FinishCause> {
    let mut nets: Vec<(FaceId, Surface, bool)> = Vec::new();
    for Pick { face: f, estimated } in picks {
        let Some(face) = body.face(f) else { continue };
        let Surface::Procedural(p) = face.surface() else {
            continue;
        };
        // a held chamfer's sampled spans claim no bound, so its proof is never one to its aim
        let certified = matches!(p.proof(), NetProof::Certified { .. });
        if !certified && !estimated {
            return Ok(None);
        }
        // The face's box is a rounded-out enclosure: a face running to the profile's ends
        // has one a few ulps past the net's knots, cut back to the domain as every reader
        // of a procedural face cuts it ([`scx_surface::one_period`], row `PF1737`).
        let window = face
            .uv_box()
            .map(|uv| scx_surface::one_period(face.surface(), uv));
        let Some((net, _)) = window.and_then(|uv| p.net_over(&uv)) else {
            return Ok(None);
        };
        nets.push((f, Surface::Nurbs(Arc::clone(net)), !certified || fitted(p)));
    }
    if nets.is_empty() {
        return Ok(None);
    }
    let mut draft = body.edit();
    let mut own = BTreeMap::new();
    let mut fit = BTreeSet::new();
    for (f, net, is_fit) in nets {
        let was = draft.edit_face(f, |r| std::mem::replace(&mut r.surface, net));
        let Some(was) = was else { return Ok(None) };
        own.insert(f, was);
        if is_fit {
            fit.insert(f);
        }
    }
    let (read, changes) = draft.finish(cx.doc).map_err(|un| un.cause)?;
    // An edit of surfaces alone keeps every id.
    let f = &changes.faces;
    if !(f.removed.is_empty() && f.split.is_empty() && f.created.is_empty()) {
        return Ok(None);
    }
    Ok(Some(Read {
        body: read,
        own,
        fitted: fit,
        changes,
    }))
}

impl Read {
    /// [`Read::body`] itself, for an edit that works on the nets and puts none back:
    /// [`Owed::FitNetRead`] is recorded for each face on a fitted one.
    #[must_use]
    pub fn kept(self, cx: &mut Cx<'_>) -> Brep {
        // sampled: as in [`Read::back`] (Owed::FitNetRead).
        for &f in &self.fitted {
            cx.scratch.owe(Owed::FitNetRead, Some(Entity::Face(f)));
        }
        self.body
    }

    /// `done`, the edit of [`Read::body`], with the faces not `asked` put back on their own
    /// surfaces where their nets were closed forms and the face ends within them, and [`Owed::FitNetRead`] recorded where a
    /// fitted net stays. Every id of `done` stands; some surfaces change. What each such face covers is
    /// read on a budget of its own, and that work is added to its report.
    ///
    /// # Errors
    ///
    /// Why the body with the surfaces put back did not finish
    /// ([`LocalDefect::Finish`](crate::LocalDefect::Finish)); [`LocalError::Stopped`], and the budget's exhaustion, of that kind.
    pub fn back<K>(
        self,
        asked: impl Fn(FaceId) -> bool,
        done: Done<K>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<K>, LocalError> {
        let mark = cx.scratch.owed_mark();
        let faces = &done.changes.faces;
        let mut draft = done.body.edit();
        let read = cx.own_budget(|budget, cx| {
            for (f, own) in self.own {
                let gone = faces.split_of(f).is_some() || faces.removed.binary_search(&f).is_ok();
                if gone || asked(f) || self.fitted.contains(&f) {
                    continue;
                }
                let Some(face) = done.body.face(f) else {
                    continue;
                };
                if !runs_past(&own, face, budget, cx.stop)? {
                    draft.edit_face(f, |r| r.surface = own);
                }
            }
            Ok::<_, LocalError>(budget.used())
        })?;
        let (body, changes) = (draft.finish(cx.doc)).map_err(|un| LocalDefect::Finish(un.cause))?;
        // sampled: a face on a fitted net is within its bound of the definition, not on it
        // (Owed::FitNetRead; the pin's B-spline base is its net).
        for &f in &self.fitted {
            if done.body.face(f).is_some() {
                cx.scratch.owe(Owed::FitNetRead, Some(Entity::Face(f)));
            }
        }
        let changes =
            self.changes
                .then(done.changes, &done.body, |o| o)
                .then(changes, &body, |o| o);
        let mut out = Done::new(body, changes, done.report);
        out.report.work += read;
        out.settle(cx.scratch, mark);
        Ok(out)
    }
}
