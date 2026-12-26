// Written for solidcorex. Apache-2.0.
//! Row `PF8087`: what a made face says of its net where the span certificate stopped at the
//! bisection floor. A rail that needs the net's own bound states it as it is traced
//! ([`Owed::NetSpanFloor`], [`crate::geom`]). Where both rails have a closed form on their
//! supports nothing did: every record of the face's edges is true, and what is not proved is the
//! face's inside against the ball. A face has no record, so its two rails' uses on it say so.

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::{Draft, EdgeId, EdgeUse, FaceId, UseGeom};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_surface::blend::BlendNet;
use scx_surface::{Definition, Surface};

/// Whether `r` may take a debt beside what it says: none, or one that owes already. A
/// certificate or a measured length is never replaced by a debt.
fn takes(r: Option<&Arc<Recorded>>) -> bool {
    r.is_none_or(|r| r.basis.owes().is_some())
}

fn net_of(surface: &Surface) -> Option<&BlendNet> {
    let Surface::Procedural(p) = surface else {
        return None;
    };
    match p.definition() {
        Definition::Blend(b) => Some(b.base()),
        _ => None,
    }
}

/// Whether `u` runs along a side of a net whose sides are at `sides` in `v`: a rail's use.
fn along_side(u: &EdgeUse, sides: [f64; 2]) -> bool {
    let UseGeom::Pcurve { curve, interval } = &u.geom else {
        return false;
    };
    let at = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t).y);
    // a rail's image is the net's side itself, `v` exactly
    sides.iter().any(|s| at.iter().all(|v| v == s))
}

/// The uses of face `id` that are to owe its net's floor spans, and what they owe: none where the
/// part of the net the face keeps has no such span, or a rail's record says it already.
fn owed(draft: &Draft, id: FaceId) -> Option<(Owed, Vec<EdgeId>)> {
    let face = draft.face(id)?;
    let net = net_of(face.surface())?;
    if !net.stops_at_floor(None) {
        return None;
    }
    let kept = face.uv_box().map(|b| b.x_interval());
    if !net.stops_at_floor(kept) {
        return None;
    }
    let owed = if net.is_far() {
        Owed::FarNetSpan
    } else {
        Owed::NetSpanFloor
    };
    let v = net.net().domain().y_interval();
    let uses = || face.record().loops.iter().flat_map(|l| &l.uses);
    let rails: Vec<&EdgeUse> = uses()
        .filter(|u| along_side(u, [v.min(), v.max()]))
        .collect();
    let states = |u: &&EdgeUse| {
        let fins = draft.edge(u.edge).map(scx_brep::Edge::fins);
        let faces = fins
            .into_iter()
            .flatten()
            .filter_map(|f| draft.face(f.face));
        faces
            .flat_map(|f| f.record().loops.iter().flat_map(|l| &l.uses))
            .filter(|x| x.edge == u.edge)
            .filter_map(|x| x.bound.as_ref())
            .any(|r| {
                let mut said = r.basis.debts().sampled();
                said.any(|o| matches!(o, Owed::NetSpanFloor | Owed::FarNetSpan))
            })
    };
    if rails.iter().any(states) {
        return None;
    }
    let mut on: Vec<EdgeId> = rails
        .iter()
        .filter(|u| takes(u.bound.as_ref()))
        .map(|u| u.edge)
        .collect();
    if on.is_empty() {
        // no rail (a lens past a chain's end), or each says something else: one use that says
        // nothing, on an edge with no record where there is one
        let free = || uses().filter(|u| takes(u.bound.as_ref()));
        let bare = free().find(|u| {
            let e = draft.edge(u.edge);
            e.is_some_and(|e| e.accuracy().is_none())
        });
        on.extend(bare.or_else(|| free().next()).map(|u| u.edge));
    }
    Some((owed, on))
}

/// Records on each of `faces` the floor spans of its net that nothing states yet: on the face's
/// own use of each rail, the basis alone (no accuracy, shape or certificate changes), so the
/// record goes with the face. The body itself notes it where no use of the face is free.
// perf: a walk over each made net's spans; the faces found are read once more
pub(super) fn state(draft: &mut Draft, faces: impl IntoIterator<Item = FaceId>) {
    let faces: BTreeSet<FaceId> = faces.into_iter().collect();
    // all are read before any is written: a rail two such faces share is not taken for said
    let found: Vec<_> = faces
        .into_iter()
        .filter_map(|id| owed(draft, id).map(|(owed, on)| (id, owed, on)))
        .collect();
    for (id, owed, on) in found {
        let basis = Basis::Sampled { owed };
        if on.is_empty() {
            draft.note(basis);
            continue;
        }
        draft.edit_face(id, |rec| {
            let uses = rec.loops.iter_mut().flat_map(|l| &mut l.uses);
            for u in uses.filter(|u| on.contains(&u.edge) && takes(u.bound.as_ref())) {
                u.bound = Some(scx_brep::op::owing(basis, u.bound.as_deref()));
            }
        });
    }
}
