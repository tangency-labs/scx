// Written for solidcorex. Apache-2.0.
//! The pass's faces on one surface across an edge become one face (rows `PF2302`, `PF2332`):
//! the pin's fillet finish runs `boolean_post_process` over every edge of the result
//! (`check_all_edges`, solidcore-blend `fillet_executive/session/finish.rs`
//! `finish_boolean_post_process`, over solidcore-kernel `boolean/merge/p1.rs`
//! `boolean_post_process_with_notifications`), and
//! deletes each edge whose two faces lie on one surface, then each vertex the deletion leaves
//! between two edges (`DeleteTopologicalVertex`, the two curves joined). Two in-line edges
//! chamfered together (a straight side drawn as two faces, so its top edge is two edges) make
//! two chamfer faces on one plane, which the pin leaves as one face with one rail along each
//! side.
//!
//! **Which edges.** As the pin's clean-up keeps them: an edge of the input left whole (its id
//! with the ends it had) stays, and so does an edge between two of the input's faces (or
//! faces merged from them). So an edge is looked at where one of its faces is the pass's own:
//! not an input face or a piece of one (the pin's kept faces, which carry the target's face
//! mark, split pieces too). That is the blend faces ([`MadeFace`]) and also the caps, corner
//! patches and fills (row `PF2332`): a round's end cap lying on the plane of the face it runs
//! out at is that face continued (4174, a boss's foot running out at a block's front face:
//! the pin keeps one front face).
//!
//! **Planes only.** Both faces planes. The pin's test also refuses an edge along the seam of a
//! closed surface, so two rounds on one cylinder stay apart where its records put a seam on
//! the edge between them (#23551, a plate's full round: 18 faces); scx's records put seams
//! elsewhere, so curved faces are left as they are until that reading is ported (partial).
//!
//! **One surface.** Two faces whose records are equal, or two analytic records of one point
//! set to the records' own rounding ([`crate::own_splits::one_point_set`]: not within the
//! zone, so planes a near-straight kink apart stay two faces; the pin's
//! `is_topological_without_growth` merges within its plane tolerance), with the same side out.
//! The higher face id goes onto the lower one's surface ([`crate::own_splits::put`], its
//! pcurves written again) and the two are merged across the edge
//! ([`scx_brep::Draft::merge_faces_across`]); the survivor is the lower id, which keeps its
//! surface, so an input face merged with a blend face keeps its own. A put or a merge that is
//! refused leaves the two faces as they are and the draft as it was, as the pin's clean-up
//! leaves an edge that is not topological: decided per edge, not a retry of the blend.
//!
//! **The vertices left.** Each end of a removed edge left between two edges has the two joined
//! ([`scx_brep::Draft::join_curves_at`]); where a join is refused the vertex stays, as the
//! pin's does when `DeleteTopologicalVertex` fails.
//!
//! **Cost.** One pass over the blend faces' edges, comparing the two surfaces' parameters; a
//! second draft and finish only where a pair merges.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, FaceId};
use scx_num::units::Length;
use scx_surface::Surface;

use crate::insert::{InsertError, MadeFace};
use crate::own_splits::{one_point_set, put, side_alike};

/// `out` (the pass's result from `input`, with `changes`) with its blend faces on one surface
/// merged across the edges between them (module docs), the changes carried on and `made`
/// naming each merged face by its survivor. Unchanged where no pair merges.
///
/// # Errors
///
/// [`InsertError::Finish`] where the merged draft does not finish.
pub(crate) fn merged(
    input: &Brep,
    out: Brep,
    changes: Changes,
    made: &mut [MadeFace],
    cx: &Cx<'_>,
) -> Result<(Brep, Changes), InsertError> {
    // the pass's own faces: every face of `out` that is not an input face or a piece of one
    // (the pin's kept faces carry the target's face mark, split pieces too): blend faces,
    // caps, corner patches and fills
    let kept = |f: FaceId| {
        input.face(f).is_some() || changes.faces.split.iter().any(|s| s.pieces.contains(&f))
    };
    let blend: BTreeSet<FaceId> = out
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| !kept(f))
        .collect();
    let mut cands: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in &blend {
        let Some(face) = out.face(f) else {
            continue;
        };
        for u in face.uses() {
            let e = u.edge();
            // an input edge left whole stays (the pin's kept edges)
            let whole = input.edge(e.id()).is_some_and(|i| i.ends() == e.ends());
            let mut fins = e.fins();
            if let (Some(a), Some(b), None, false) = (fins.next(), fins.next(), fins.next(), whole)
                && a.face != b.face
            {
                cands.insert(e.id());
            }
        }
    }
    if cands.is_empty() {
        return Ok((out, changes));
    }
    let mut draft = out.edit();
    // the faces of this pass's blend, as merges leave them
    let mut ours = blend;
    let mut into: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for e in cands {
        let Some((ends, a, b)) = draft.edge(e).and_then(|edge| {
            let mut fins = edge.fins();
            match (fins.next(), fins.next(), fins.next()) {
                (Some(a), Some(b), None) => Some((edge.ends(), a, b)),
                _ => None,
            }
        }) else {
            continue;
        };
        let (lo, hi) = (a.face.min(b.face), a.face.max(b.face));
        if lo == hi || !(ours.contains(&lo) || ours.contains(&hi)) {
            continue;
        }
        // a live face keeps the surface it has in `out`: a survivor keeps its own
        let (Some(fl), Some(fh)) = (out.face(lo), out.face(hi)) else {
            continue;
        };
        let (sl, sh) = (fl.surface(), fh.surface());
        // planes only: the pin keeps two rounds on one cylinder apart where its seam test
        // (`is_topological`: no edge along a closed surface's seam) holds them, which turns on
        // where its records put their seams (#23551: a plate's full round, 18 faces); that
        // reading is not ported, so curved faces stay as they are (partial)
        if !matches!((sl, sh), (Surface::Plane(_), Surface::Plane(_))) {
            continue;
        }
        let bound = if sl == sh {
            None
        } else {
            match one_point_set(fl, fh, sl, sh) {
                Some(round_off) if side_alike(fh, sh, sl, cx) => Some(round_off.zone()),
                _ => continue,
            }
        };
        let before = draft.clone();
        let put_on =
            bound.is_none_or(|by: Length| put(&mut draft, hi, &(sl.clone(), by), cx).is_some());
        let joined = put_on
            .then(|| draft.merge_faces_across(e, &BTreeSet::new(), cx.doc).ok())
            .flatten();
        let Some(m) = joined else {
            draft = before;
            continue;
        };
        // a face merged with an input face is the input face continued (the pin's kept faces)
        if ours.contains(&m.survivor) && ours.contains(&m.absorbed) {
            ours.remove(&m.absorbed);
        } else {
            ours.remove(&m.survivor);
            ours.remove(&m.absorbed);
        }
        into.insert(m.absorbed, m.survivor);
        for v in ends {
            if draft.vertex(v).is_some_and(|x| x.edges().count() == 2) {
                let _kept = draft.join_curves_at(v, cx.doc);
            }
        }
    }
    if into.is_empty() {
        return Ok((out, changes));
    }
    for m in made.iter_mut() {
        while let Some(&s) = into.get(&m.face) {
            m.face = s;
        }
    }
    let (body, next) = draft
        .finish(cx.doc)
        .map_err(|u| InsertError::Finish(Box::new(u.cause)))?;
    let changes = changes.then(next, &body, |o| o);
    Ok((body, changes))
}

/// Row `PF2489`: each plain Join's rib (an edge of `joined`) between two faces on one shared
/// net (geom's group, [`crate::geom`]: the same surface by construction, the one `Arc`, never
/// a comparison of records), or between two faces of one planar group on its one plane (row
/// `PF2540`: both faces name the group, `planar`), removed, the two faces merged across it
/// ([`scx_brep::Draft::merge_faces_across`]) and each end of the rib left between two edges
/// joined, as [`merged`] does after its merges: on the curve the two share with the faces'
/// pcurves running on ([`scx_brep::Draft::join_edges_at`]) where they do, else with the
/// faces' pcurves written anew ([`scx_brep::Draft::join_curves_at`]); `made`
/// names each merged face by its survivor. A merge the draft refuses leaves the two faces as
/// they are (decided per rib, as the pin's clean-up leaves an edge it cannot delete; not a
/// retry of the blend), as does a join refused at a vertex.
pub(crate) fn across_shared_nets(
    draft: &mut scx_brep::Draft,
    joined: &[EdgeId],
    planar: &[(EdgeId, (usize, usize))],
    made: &mut [MadeFace],
    cx: &Cx<'_>,
) {
    let mut into: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    for &e in joined {
        if !seen.insert(e) {
            continue;
        }
        let Some((ends, a, b)) = draft.edge(e).and_then(|edge| {
            let mut fins = edge.fins();
            match (fins.next(), fins.next(), fins.next()) {
                (Some(a), Some(b), None) if a.face != b.face => Some((edge.ends(), a.face, b.face)),
                _ => None,
            }
        }) else {
            continue;
        };
        // a planar group's two faces (row PF2540): both ended on this rib, as members of
        // one group, each on the group's one plane
        let one_group = || {
            let mut of = planar.iter().filter(|(r, _)| *r == e).map(|(_, g)| *g);
            matches!((of.next(), of.next(), of.next()), (Some(x), Some(y), None) if x == y)
        };
        let one_net = match (
            draft.face(a).map(|f| f.surface().clone()),
            draft.face(b).map(|f| f.surface().clone()),
        ) {
            (Some(Surface::Procedural(p)), Some(Surface::Procedural(q))) => {
                std::sync::Arc::ptr_eq(&p, &q)
            }
            (Some(Surface::Plane(p)), Some(Surface::Plane(q))) => p == q && one_group(),
            _ => false,
        };
        if !one_net {
            continue;
        }
        let Ok(m) = draft.merge_faces_across(e, &BTreeSet::new(), cx.doc) else {
            continue;
        };
        into.insert(m.absorbed, m.survivor);
        for v in ends {
            if draft.vertex(v).is_some_and(|x| x.edges().count() == 2) {
                // perf: the pcurves running on are joined as they stand; only a join whose
                // pcurves do not (refused for that, the draft unchanged) writes the faces'
                // loops again, the one route the pin has
                if draft.join_edges_at(v, &BTreeSet::new()).is_err() {
                    let _kept = draft.join_curves_at(v, cx.doc);
                }
            }
        }
    }
    for m in made.iter_mut() {
        while let Some(&s) = into.get(&m.face) {
            m.face = s;
        }
    }
}
