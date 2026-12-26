// Written for solidcorex. Apache-2.0.
//! Procedural faces read as their nets (row `PF1050`; the pin's
//! `OffsetExecutive::replace_implicit_offsets`, which takes every B-spline base, a surface of
//! extrusion's included, since solidcore#1476).
//!
//! The face-by-face join intersects NURBS and closed-form surfaces, never a procedural
//! definition (the executive's [`OffsetUnsupported::Kind`]). An asked face, or a neighbour
//! across an asked face's edge, whose surface is a procedural sweep, revolution, extrusion,
//! surface in a volume, offset or draft wall is put on its net (the definition's NURBS image,
//! [`Procedural::net_over`] over the face's `uv` box: the same `uv`, so its pcurves stand)
//! and the offset is made on that body, as the pin's B-spline subclasses are their nets.
//!
//! **Which nets.** Only a net whose certificate came within its aim
//! ([`NetProof::Certified`]); an unproven one stays the executive's refusal, but for a chamfer
//! held along its faces' sections ([`scx_surface::blend::Blend::held_along`], row `PF1992`):
//! its net is always the sampled fit, its bound an estimate, and it is read as a fitted net is,
//! owing the same. A blend is not
//! read: the blend route carries it by its definition (`crate::blends`), but for a chamfer
//! (a chord section) asked itself, or a smooth (Gn) round asked with both its supports at its
//! distance, whose offset is no such blend: it is read on its net, as the pin's `ProceduralBlend` is (rows `PF770`, `PF2002`).
//!
//! **After.** A face not asked whose net is the definition's closed form (a revolution or an
//! extrusion of a line or conic, a screw with no approximation: the net is the definition to
//! the rounding of its control data) is put back on its procedural surface. A fitted net (a
//! sweep along a path, a screw's approximation, a surface in a volume, an offset, a draft
//! wall) is within [`Procedural::bound`] of the definition, not on it: the face keeps the net,
//! as the pin's B-spline does, and the operation owes [`Owed::FitNetRead`] (the proof that the
//! result's faces on such a net lie within the resolution of the definition the caller made).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, Entity, FaceId};
use scx_num::cert::Owed;
use scx_num::units::Length;
use scx_surface::{Definition, Motion, NetProof, Procedural, Surface};

use crate::error::{OffsetDefect, OffsetError};
use crate::join::{Gated, Passed};

/// The own surfaces of the faces a [`read`] put on their nets, by face (the read keeps every
/// id): what a round beside one is recorded to roll on. Empty where nothing was read.
pub(crate) type OwnSurfaces = BTreeMap<FaceId, Surface>;

/// A body with procedural faces put on their nets, and what to put back.
pub(crate) struct Read {
    /// The body read.
    pub(crate) body: Brep,
    /// Each face read, with its own surface.
    pub(crate) own: OwnSurfaces,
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

/// The asked faces and their neighbours on procedural surfaces other than blends, put on
/// their certified nets; `None` where there is none, or one whose net does not cover the face
/// or is unproven (the join then refuses it by name).
pub(crate) fn read(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Read>, OffsetError> {
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    for &(id, _) in asks {
        let Some(face) = body.face(id) else { continue };
        near.insert(id);
        for u in face.uses() {
            near.extend(u.edge().fins().map(|f| f.face));
        }
    }
    let mut nets: Vec<(FaceId, Surface, bool)> = Vec::new();
    for f in near {
        let Some(face) = body.face(f) else { continue };
        let Surface::Procedural(p) = face.surface() else {
            continue;
        };
        // a chamfer is read only where it is asked itself, a smooth round only where it is
        // asked with both its supports at its distance (`crate::blends`; apart from them it
        // stays that route's `Distance` refusal)
        let mut held = false;
        if let Definition::Blend(b) = p.definition() {
            held = b.base().blend().held_along();
            let ask = |g: FaceId| asks.iter().find(|&&(a, _)| a == g).map(|&(_, d)| d);
            let read_it = ask(f).is_some()
                && match b.base().blend().section() {
                    scx_surface::blend::Section::Chord => true,
                    scx_surface::blend::Section::Smooth { .. } => matches!(
                        crate::blends::stored(body, &OwnSurfaces::new(), f, b),
                        Ok(Some((supports, ..))) if supports.iter().all(|&g| ask(g) == ask(f))
                    ),
                    _ => false,
                };
            if !read_it {
                continue;
            }
        }
        // a held chamfer's sampled spans claim no bound, so its proof is never one to its aim
        let certified = matches!(p.proof(), NetProof::Certified { .. });
        let estimated = held && !certified;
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
        nets.push((f, Surface::Nurbs(Arc::clone(net)), estimated || fitted(p)));
    }
    if nets.is_empty() {
        return Ok(None);
    }
    let mut draft = body.edit();
    let mut own = OwnSurfaces::new();
    let mut fit = BTreeSet::new();
    for (f, net, is_fit) in nets {
        let was = draft.edit_face(f, |r| std::mem::replace(&mut r.surface, net));
        let Some(was) = was else { return Ok(None) };
        own.insert(f, was);
        if is_fit {
            fit.insert(f);
        }
    }
    let (read, changes) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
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

/// `made`, the offset of [`Read::body`], with the faces not asked put back on their own
/// surfaces where their nets were closed forms, and [`Owed::FitNetRead`] recorded where a
/// fitted net stays. The body `made`'s gate passed is kept, as the one before this step
/// where it was `made`'s own ([`Passed::Before`]: the ids stand, some surfaces change).
pub(crate) fn back(
    read: Read,
    asks: &[(FaceId, Length)],
    made: Gated,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    let Gated { done, passed } = made;
    let mark = cx.scratch.owed_mark();
    let asked = |f: FaceId| asks.iter().any(|&(a, _)| a == f);
    let faces = &done.changes.faces;
    let now = |f: FaceId| {
        if faces.split_of(f).is_some() || faces.removed.binary_search(&f).is_ok() {
            None
        } else {
            Some(f)
        }
    };
    let mut draft = done.body.edit();
    for (f, own) in read.own {
        if asked(f) || read.fitted.contains(&f) {
            continue;
        }
        if let Some(g) = now(f) {
            draft.edit_face(g, |r| r.surface = own);
        }
    }
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    // sampled: a face on a fitted net is within its bound of the definition, not on it
    // (Owed::FitNetRead; the pin's B-spline base is its net).
    for &f in &read.fitted {
        if done.body.face(f).is_some() {
            cx.scratch.owe(Owed::FitNetRead, Some(Entity::Face(f)));
        }
    }
    let changes = read
        .changes
        .then(done.changes, &done.body, |o| o)
        .then(changes, &body, |o| o);
    let passed = passed.map(|p| match p {
        Passed::Result => Passed::Before(done.body),
        before @ Passed::Before(_) => before,
    });
    let mut out = Done::new(body, changes, done.report);
    out.settle(cx.scratch, mark);
    Ok(Gated { done: out, passed })
}
