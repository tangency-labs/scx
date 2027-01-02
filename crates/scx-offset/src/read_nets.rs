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
//! The reading and the way back are [`scx_local::read_nets`], shared with a face's move (row `PF8753`).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Face, FaceId, FinishCause};
use scx_local::read_nets::{Pick, Read};
use scx_local::{LocalDefect, LocalError};
use scx_num::units::Length;
use scx_surface::{Definition, Surface};

use crate::error::{OffsetDefect, OffsetError};
use crate::join::{Gated, Passed};

/// The own surfaces of the faces a [`read`] put on their nets, by face (the read keeps every
/// id): what a round beside one is recorded to roll on. Empty where nothing was read.
pub(crate) type OwnSurfaces = BTreeMap<FaceId, Surface>;

fn unfinished(cause: FinishCause) -> OffsetError {
    OffsetError::Defect(OffsetDefect::Finish(cause))
}

/// The asked faces and their neighbours on procedural surfaces other than blends, put on
/// their certified nets; `None` where there is none, or one whose net does not cover the face
/// or is unproven (the join then refuses it by name). A wall across a neighbour that is a blend and
/// that is a revolution or an extrusion goes on its net with them where all can: the blend may be
/// taken off and its walls run on, and such a net is its definition's closed form, put back after.
/// A wall whose net is a fit stays as it is, since it would keep the net.
pub(crate) fn read(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &Cx<'_>,
) -> Result<Option<Read>, OffsetError> {
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    for &(id, _) in asks {
        let Some(face) = body.face(id) else { continue };
        near.insert(id);
        for u in face.uses() {
            near.extend(u.edge().fins().map(|f| f.face));
        }
    }
    let defined = |f: FaceId, of: fn(&Definition) -> bool| matches!(body.face(f).map(Face::surface), Some(Surface::Procedural(p)) if of(p.definition()));
    let mut far = near.clone();
    for &blend in &near {
        if !defined(blend, |d| matches!(d, Definition::Blend(_))) {
            continue;
        }
        for u in body.face(blend).into_iter().flat_map(Face::uses) {
            far.extend(u.edge().fins().map(|n| n.face).filter(|&g| {
                defined(g, |d| {
                    matches!(d, Definition::Revolution(_) | Definition::Extrusion(_))
                })
            }));
        }
    }
    if far.len() > near.len()
        && let Some(read) = on_nets(body, far, asks, cx)?
    {
        return Ok(Some(read));
    }
    on_nets(body, near, asks, cx)
}

/// `body` with the walls beside the rounds `gone` on their nets, for the deletion of the rounds
/// (row `PF8990`): the deletion runs an analytic or a NURBS wall on to the sharp edge, and
/// refuses a procedural one. The offset that follows reads the same nets. `None` as [`read`]
/// gives it: the deletion then refuses the wall by name.
pub(crate) fn beside(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    for face in gone.iter().filter_map(|&f| body.face(f)) {
        for u in face.uses() {
            near.extend(u.edge().fins().map(|f| f.face));
        }
    }
    near.retain(|f| !gone.contains(f));
    let read = on_nets(body, near, &[], cx)?;
    Ok(read.map(|read| read.kept(cx)))
}

/// [`read`] for the faces `near`.
fn on_nets(
    body: &Brep,
    near: BTreeSet<FaceId>,
    asks: &[(FaceId, Length)],
    cx: &Cx<'_>,
) -> Result<Option<Read>, OffsetError> {
    let mut picks = Vec::new();
    for f in near {
        let Some(face) = body.face(f) else { continue };
        let Surface::Procedural(p) = face.surface() else {
            continue;
        };
        // a chamfer is read only where it is asked itself, a smooth round only where it is
        // asked with both its supports at its distance (`crate::blends`; apart from them it
        // stays that route's `Distance` refusal)
        let mut estimated = false;
        if let Definition::Blend(b) = p.definition() {
            estimated = b.base().blend().held_along();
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
        picks.push(Pick { face: f, estimated });
    }
    if picks.is_empty() {
        return Ok(None);
    }
    // where each flat face asked moves to: a wall beside it is read as far as that
    let onto: Vec<(FaceId, scx_surface::Plane)> = asks
        .iter()
        .filter_map(|&ask| crate::join::moved_planes(body, &[ask]))
        .flatten()
        .filter_map(|(f, s)| match s {
            Surface::Plane(p) => Some((f, p)),
            _ => None,
        })
        .collect();
    let stands = |f| asks.iter().all(|a| a.0 != f);
    scx_local::read_nets::read_onto(body, picks, &onto, stands, cx).map_err(|e| match e {
        LocalError::Defect(LocalDefect::Finish(cause)) => unfinished(cause),
        e => OffsetError::of_move(e),
    })
}

/// `made`, the offset of [`Read::body`], put back ([`Read::back`]). The body `made`'s gate
/// passed is kept, as the one before this step where it was `made`'s own ([`Passed::Before`]:
/// the ids stand, some surfaces change).
pub(crate) fn back(
    read: Read,
    asks: &[(FaceId, Length)],
    made: Gated,
    cx: &mut Cx<'_>,
) -> Result<Gated, OffsetError> {
    let Gated { done, passed } = made;
    let passed = passed.map(|p| match p {
        Passed::Result => Passed::Before(done.body.clone()),
        before @ Passed::Before(_) => before,
    });
    let asked = |f: FaceId| asks.iter().any(|&(a, _)| a == f);
    let done = read.back(asked, done, cx).map_err(|e| match e {
        LocalError::Defect(LocalDefect::Finish(cause)) => unfinished(cause),
        e => OffsetError::of_read(e),
    })?;
    Ok(Gated { done, passed })
}
