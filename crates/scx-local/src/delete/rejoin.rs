// Written for solidcorex. Apache-2.0.
//! Deleted pieces of a split plane face joined to a piece that stays (SolidCraft #32212, the
//! pin's `rejoin_split_pieces`, `kernel-solidcore/src/delete_face.rs`, tried first in its
//! `heal_selection_joining`).
//!
//! Where every deleted face is a piece of a split plane face, joined (through other deleted
//! pieces on its plane) to a piece that stays, the piece that stays, run on over its plane,
//! covers the deleted ones exactly. The heal is then the join of the pieces across the edges
//! between them, and nothing else of the body moves. The corner closures do not see that:
//! they close the gap where the neighbours' planes meet, which drags the end of a split line
//! on the next face along with it (a block's +X and +Y sides split at half height, the upper
//! +X piece deleted: the +Y split line's end went from mid height to the top corner, its
//! pieces 300 and 100 for 200 and 200).
//!
//! `None` (the closures go on as before) where some deleted face is no such piece, or the
//! join does not take every deleted piece: no delete the closures heal is refused for it.
//! This is the pin's own up-front route, not a retry.
//!
//! The pin decides "one plane" within a tolerance of the body's size (`size * 1e-5`) and
//! joins through SMLib's `merge_faces`. Here the planes are one exactly, on their stored
//! numbers (equal normals, the second origin on the first plane: [`super::one_plane`], as
//! the fuse closure decides), so the join moves no point; the draft's own heal joins the
//! faces across those edges alone and every other edge is protected.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find::Sets;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_surface::Surface;

use super::{Deleted, one_plane};
use crate::error::{LocalDefect, LocalError};

/// The body with the deleted pieces `gone` joined to the plane pieces that stay, as the
/// [module](self) says, or `None` where that is not the heal.
///
/// # Errors
///
/// [`LocalError::Stopped`] from `cx`, and [`LocalDefect`] for a protected edge the draft does
/// not hold (none: every one is the body's).
pub(super) fn rejoin_split_pieces(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Deleted>>, LocalError> {
    let plane = |f: FaceId| match body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Plane(p)) => Some(p),
        _ => None,
    };
    let mut sets: Sets<FaceId> = Sets::default();
    let mut seams: BTreeSet<EdgeId> = BTreeSet::new();
    for e in body.edges() {
        let mut fins = e.fins();
        let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
            continue;
        };
        let (a, b) = (a.face, b.face);
        if a == b || !(gone.contains(&a) || gone.contains(&b)) {
            continue;
        }
        let (Some(p), Some(q)) = (plane(a), plane(b)) else {
            continue;
        };
        if !one_plane(p, q) {
            continue;
        }
        sets.join(a, b);
        seams.insert(e.id());
    }
    if seams.is_empty() {
        return Ok(None);
    }
    // The least staying face of each group: the surface its deleted pieces take.
    let mut kept: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for f in body.faces().map(scx_brep::Face::id) {
        if !gone.contains(&f) {
            kept.entry(sets.root(f)).or_insert(f);
        }
    }
    let mut takes: Vec<(FaceId, FaceId)> = Vec::with_capacity(gone.len());
    for &g in gone {
        match kept.get(&sets.root(g)) {
            Some(&k) => takes.push((g, k)),
            None => return Ok(None),
        }
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut draft = body.edit();
    for (g, k) in takes {
        let (Some(gf), Some(kf)) = (body.face(g), body.face(k)) else {
            return Ok(None);
        };
        if gf.surface() == kf.surface() {
            continue;
        }
        let surface = kf.surface().clone();
        if draft.edit_face(g, |rec| rec.surface = surface).is_none()
            || draft.write_pcurves(g, cx.doc).is_err()
        {
            return Ok(None);
        }
    }
    let protected: BTreeSet<EdgeId> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|e| !seams.contains(e))
        .collect();
    draft
        .heal(&protected, cx.doc)
        .map_err(LocalDefect::Absent)?;
    let Ok((made, changes)) = draft.finish(cx.doc) else {
        return Ok(None);
    };
    // Every deleted piece is gone: a join that left one standing is not this heal.
    if made.faces().len() + gone.len() != body.faces().len() {
        return Ok(None);
    }
    Ok(Some(Done::new(
        made,
        changes,
        Report::new(Vec::new(), Vec::new(), Vec::new(), 0),
    )))
}
