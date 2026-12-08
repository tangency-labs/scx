// Written for solidcorex. Apache-2.0.
//! The feature split (row `PF1277`, rulings 12-06 "PF1277 feature split"): an inward
//! shell whose offset changes topology because a pocket's grown walls break through the
//! body's own offset (a hole close to a rim, rig 19692).
//!
//! **Why it holds.** A body with pockets is `A \ B`: `A` is the body with the pockets filled,
//! `B` is the material they take away. A point lies at least the wall inside `A \ B` exactly
//! when it lies at least the wall inside `A` and at least the wall away from `B`, so the
//! eroded body is `erode(A) \ dilate(B)`. The joins match the offset's: a pocket's concave
//! edges in the body (its floor's) are convex edges of `B`, which `B`'s outward offset joins
//! sharp as the body's inward offset does; its rim's convex edges are where `A`'s moved face
//! meets `B`'s moved walls, as in the body's offset. `A`'s own edges keep their sides. So the cavity is `A`'s
//! inward offset less `B`'s outward offset, both by `offset_faces` with the shell's join, and
//! the shell is the body less the cavity, by the Boolean. No face is offset by a distance
//! other than the wall, and no new constant is used.
//!
//! **The pockets.** A pocket is the faces reached across one loop of a face `F`, flooding
//! without crossing `F`. It counts only when every edge it shares with the rest of the body
//! lies on that loop, every such edge is convex along its whole length (the pocket opens
//! through `F`; a boss's rim is concave), something of the body stays beside `F`, and the
//! pocket's deletion closes: it drops that loop from `F` (`scx_local`'s loop drop). A piece
//! whose deletion refuses (the rest of a body beyond its rim) is not a pocket. `B` is the union of each pocket's material: the body with that pocket alone
//! deleted, less the body, by the Boolean. Each is grown alone and taken off the cavity in
//! turn, so grown pockets that run into each other (six holes on a ring) need no union of
//! their own.
//!
//! **Through features** (row `PF1485`). The flood stops at a far rim: a hole loop of another
//! face, which keeps its outer loop, with a convex edge (a hole drilled from one face out
//! through another); a hole loop with no convex edge (a boss's foot) is crossed. The piece
//! then leaves the body across `F`'s loop and each far rim only, and its deletion drops every
//! one of those loops. Every far rim must be convex along its whole length too; a piece that
//! runs through to a rim convex only in part declines the split (the shell's refusal stands).
//!
//! **Notches** (#26798, ledger-offset-19). A notch cut across a rim leaves the body across
//! several faces (a round and the side under it), not across one loop of one face, so the
//! flood above never bounds it. Among the faces no pocket took, a notch is a set of two or
//! more faces joined by edges concave along their whole length (its floor and walls), every
//! edge it shares with the rest convex along its whole length, with something of the body
//! left beside it. Its deletion fills it from its neighbours, so `A` holds the body, and the
//! same identity and joins hold: the concave edges are `B`'s convex ones, the convex rim is
//! where `A`'s moved faces meet `B`'s moved walls. A notch whose deletion refuses declines
//! the split, as a through feature does. The pin's merge builds such a body with the notch's
//! back wall inset ended at the round's step under the opening, a wall thinner than asked
//! there (docs/12 `shell-notch-wall-ends-at-step`); the split carries it up to the opening.
//!
//! **Where.** It is tried only where the shell's offset refuses with `TopologyChanges` and
//! the shell's other routes declined. An open shell takes it too (row `PF1485`): its cavity
//! opens through the open faces, so `A`'s cavity is `A`'s offset with the same faces open
//! (`offset_faces_opened`), and the identity holds because no feature has an open face (a
//! feature with one is not split) and the wall beside an open face is the distance to the
//! other faces, which the features' walls are. A feature's far rim may lie on an open face:
//! the deletion drops that loop, the open face keeps its id, and the grown feature runs past
//! it. Bodies that build today keep their route. A step that refuses returns `None`, and the
//! caller's refusal stands. The pin resolves the same bodies by merging its raw offset with
//! itself (`SmMerge::PiecewiseMerge`). That self-merge is the route not taken here: it is
//! row PF1491.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{ConvexAlong, convex_along};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_local::LocalError;
use scx_num::budget::Budget;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;

use crate::error::OffsetError;
use crate::join::{Join, offset_body_by, offset_faces_opened};
use crate::shell::{Shelled, solid_boolean};

/// Whether `lp` is a hole of its face that leaves the face its outer loop when dropped: it
/// runs as a hole does (`is_outer` is `Some(false)`) and another loop of the face runs as the
/// outer one (`Some(true)`). A through feature's far rim is such a loop (module docs); a tube's
/// end circles, which close in no uv region, are not.
fn hole_of(body: &Brep, face: FaceId, lp: usize) -> bool {
    let Some(f) = body.face(face) else {
        return false;
    };
    let surface = f.surface();
    let mut this = false;
    let mut outer = false;
    for (i, l) in f.loops().enumerate() {
        let turn = l.record().is_outer(surface);
        if i == lp {
            this = turn == Some(false);
        } else {
            outer |= turn == Some(true);
        }
    }
    this && outer
}

/// One feature of the body: its faces, and whether it runs through to a far rim.
pub(crate) struct Feature {
    faces: Vec<FaceId>,
    through: bool,
}

/// The faces of each feature of `body` (module docs); empty where there is none. `None` where
/// a piece runs through to a far rim that is not convex along its whole length: such a piece
/// is no through feature, and the split declines rather than offsetting it as part of `A`
/// (the shell's refusal stands).
pub(crate) fn pockets(body: &Brep, cx: &Cx<'_>) -> Option<Vec<Feature>> {
    let mut found: Vec<Feature> = Vec::new();
    let mut budget = Budget::unlimited();
    // Whether an edge is convex along its whole length, each edge asked once.
    let mut seen: BTreeMap<EdgeId, bool> = BTreeMap::new();
    let mut convex = |seen: &mut BTreeMap<EdgeId, bool>, e: EdgeId| {
        *seen.entry(e).or_insert_with(|| {
            matches!(
                convex_along(body, e, EFF_ZERO_RAD, &mut budget, cx.stop),
                Ok(ConvexAlong::Convex)
            )
        })
    };
    let mut taken: BTreeSet<FaceId> = BTreeSet::new();
    let total = body.faces().len();
    for f in body.faces() {
        let fid = f.id();
        if taken.contains(&fid) {
            continue;
        }
        let loops = f.loops().count();
        for lp in f.loops() {
            let rim: BTreeSet<_> = lp.uses().map(|u| u.edge().id()).collect();
            let mut seeds: Vec<FaceId> = Vec::new();
            for u in lp.uses() {
                for x in u.edge().fins() {
                    if x.face != fid {
                        seeds.push(x.face);
                    }
                }
            }
            if seeds.is_empty() || seeds.iter().any(|s| taken.contains(s)) {
                continue;
            }
            // Flood from across the loop without crossing `F`, stopping at a far rim: a hole
            // loop of another face (`hole_of`), met where a through feature leaves.
            let mut piece: BTreeSet<FaceId> = seeds.iter().copied().collect();
            let mut far: BTreeMap<FaceId, (usize, BTreeSet<EdgeId>)> = BTreeMap::new();
            let mut stack = seeds;
            let mut bounded = true;
            while let Some(g) = stack.pop() {
                let Some(gf) = body.face(g) else {
                    bounded = false;
                    break;
                };
                for u in gf.uses() {
                    let e = u.edge();
                    for x in e.fins() {
                        if x.face == fid {
                            // An edge shared with `F` must lie on this loop.
                            bounded &= rim.contains(&e.id());
                        } else if x.face == g || piece.contains(&x.face) {
                        } else if let Some((at, _)) = far.get(&x.face) {
                            // A far rim face is left across that one loop only.
                            let on = body
                                .face(x.face)
                                .and_then(|h| h.loops().nth(*at))
                                .is_some_and(|l| l.uses().any(|v| v.edge().id() == e.id()));
                            bounded &= on;
                        } else {
                            let at = body.face(x.face).and_then(|h| {
                                h.loops()
                                    .position(|l| l.uses().any(|v| v.edge().id() == e.id()))
                            });
                            match at {
                                Some(at) if hole_of(body, x.face, at) => {
                                    let mut edges = BTreeSet::new();
                                    if let Some(l) =
                                        body.face(x.face).and_then(|h| h.loops().nth(at))
                                    {
                                        edges.extend(l.uses().map(|v| v.edge().id()));
                                    }
                                    // A hole loop with no convex edge (a boss's foot) is
                                    // crossed: the face beyond belongs to the piece.
                                    if edges.iter().any(|&d| convex(&mut seen, d)) {
                                        far.insert(x.face, (at, edges));
                                    } else {
                                        piece.insert(x.face);
                                        stack.push(x.face);
                                    }
                                }
                                _ => {
                                    piece.insert(x.face);
                                    stack.push(x.face);
                                }
                            }
                        }
                    }
                }
            }
            // Something of the body stays beside `F`: another loop of it, or another face.
            let stays = loops > 1 || piece.len() + far.len() + 1 < total;
            if !bounded || !stays || piece.contains(&fid) || far.keys().any(|h| piece.contains(h)) {
                continue;
            }
            let opens = rim.iter().all(|&e| convex(&mut seen, e));
            if opens
                && !far
                    .values()
                    .all(|(_, e)| e.iter().all(|&d| convex(&mut seen, d)))
            {
                return None;
            }
            if opens {
                taken.extend(piece.iter().copied());
                found.push(Feature {
                    faces: piece.into_iter().collect(),
                    through: !far.is_empty(),
                });
            }
        }
    }
    found.extend(notches(body, &taken, cx));
    Some(found)
}

/// The notches of `body` among faces no pocket took (module docs, **Notches**): each set of
/// two or more faces joined by edges concave along their whole length, every edge it shares
/// with the rest of the body convex along its whole length, with something of the body left
/// beside it. Each is a feature that leaves the body across several faces, so a deletion that
/// refuses declines the split (as a through feature's).
fn notches(body: &Brep, taken: &BTreeSet<FaceId>, cx: &Cx<'_>) -> Vec<Feature> {
    let mut budget = Budget::unlimited();
    // Each edge's side, asked once: `Some(true)` convex, `Some(false)` concave along its whole
    // length; `None` for any other answer (tangent, mixed, undecided or not read), which
    // neither joins a notch nor bounds one.
    let mut seen: BTreeMap<EdgeId, Option<bool>> = BTreeMap::new();
    let mut along = |e: EdgeId| {
        *seen.entry(e).or_insert_with(|| {
            match convex_along(body, e, EFF_ZERO_RAD, &mut budget, cx.stop) {
                Ok(ConvexAlong::Convex) => Some(true),
                Ok(ConvexAlong::Concave) => Some(false),
                _ => None,
            }
        })
    };
    let total = body.faces().len();
    let mut done: BTreeSet<FaceId> = taken.clone();
    let mut found = Vec::new();
    for f in body.faces() {
        if done.contains(&f.id()) {
            continue;
        }
        // The faces reached from `f` across concave edges, and the edges they share with any
        // other face.
        let mut piece: BTreeSet<FaceId> = BTreeSet::from([f.id()]);
        let mut rim: BTreeSet<EdgeId> = BTreeSet::new();
        let mut stack = vec![f.id()];
        while let Some(g) = stack.pop() {
            let Some(gf) = body.face(g) else { continue };
            for u in gf.uses() {
                let e = u.edge();
                for x in e.fins() {
                    if x.face == g || piece.contains(&x.face) {
                        continue;
                    }
                    if along(e.id()) == Some(false) {
                        piece.insert(x.face);
                        stack.push(x.face);
                    } else {
                        rim.insert(e.id());
                    }
                }
            }
        }
        done.extend(piece.iter().copied());
        // An edge seen from outside before its far face joined is no rim edge.
        rim.retain(|&e| {
            body.edge(e)
                .is_some_and(|e| e.fins().any(|x| !piece.contains(&x.face)))
        });
        if piece.len() < 2
            || piece.len() >= total
            || piece.iter().any(|g| taken.contains(g))
            || rim.is_empty()
            || !rim.iter().all(|&e| along(e) == Some(true))
        {
            continue;
        }
        found.push(Feature {
            faces: piece.into_iter().collect(),
            through: true,
        });
    }
    found
}

/// The inward shell of `body` by the wall `thickness` (negative), built as the body less
/// `A`'s inward offset (open through `opened`) less `B`'s outward offset (module docs). `None`
/// where the body has no feature, or a step refuses (the caller's refusal stands). A stop or
/// an exhausted budget is returned.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] from any step.
pub(crate) fn shell_by_features(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    if thickness.mm() >= 0.0 {
        return Ok(None);
    }
    let kept = |e: OffsetError| match e {
        OffsetError::Stopped | OffsetError::Exhausted => Err(e),
        _ => Ok(None),
    };
    // A feature with an open face is no feature of the shell: its faces are the wall's.
    let Some(found) = pockets(body, cx) else {
        return Ok(None);
    };
    let pieces: Vec<Feature> = found
        .into_iter()
        .filter(|p| p.faces.iter().all(|f| !opened.contains(f)))
        .collect();
    let delete = |faces: &[FaceId], cx: &mut Cx<'_>| match scx_local::delete_faces(body, faces, cx)
    {
        Ok(d) => Ok(Some(d)),
        Err(LocalError::Stopped) => Err(OffsetError::Stopped),
        Err(_) => Ok(None),
    };
    // Each pocket's deletion alone, kept for its material; a piece whose deletion refuses is
    // not a pocket. A through feature whose deletion refuses would stay in `A`, whose offset
    // then meets the same change of topology: the split declines at once.
    let mut alone = Vec::new();
    for piece in pieces {
        match delete(&piece.faces, cx)? {
            Some(one) => alone.push((piece.faces, one)),
            None if piece.through => return Ok(None),
            None => {}
        }
    }
    if alone.is_empty() {
        return Ok(None);
    }
    let all_faces: Vec<FaceId> = alone.iter().flat_map(|(p, _)| p.iter().copied()).collect();
    let Some(filled) = delete(&all_faces, cx)? else {
        return Ok(None);
    };
    let a = filled.body;
    // The open faces are kept by the deletions (a feature's rim face loses only that loop).
    if opened.iter().any(|&o| a.face(o).is_none()) {
        return Ok(None);
    }
    let mut work = filled.report.work;
    // perf: per pocket a deletion, a Boolean, an offset and a Boolean, and one offset of `A`
    // and a Boolean for the shell, against the one offset and one Boolean of the shell's own
    // route; taken only where that route refused (`TopologyChanges`).
    let a_asks: Vec<(FaceId, Length)> = a
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !opened.contains(f))
        .map(|f| (f, thickness))
        .collect();
    let inner = match offset_faces_opened(&a, &a_asks, opened, join, cx) {
        Ok(o) => o.done,
        Err(e) => return kept(e),
    };
    let inner = match crate::apex::capped(&a, &a_asks, join, inner, cx) {
        Ok(o) => o,
        Err(e) => return kept(e),
    };
    work = work.saturating_add(inner.report.work);
    let mut cavity = inner.body;
    let out = Length::from_mm(-thickness.mm());
    // Each pocket grown alone: grown pockets may run into each other, which their union
    // (taken here as one subtraction after another) settles.
    for (_, one) in alone {
        work = work.saturating_add(one.report.work);
        let b = match solid_boolean(&one.body, body, BooleanOp::Subtract, cx) {
            Ok(d) => d,
            Err(e) => return kept(OffsetError::Boolean(e)),
        };
        work = work.saturating_add(b.report.work);
        let b_asks: Vec<(FaceId, Length)> = b.body.faces().map(|f| (f.id(), out)).collect();
        let grown = match offset_body_by(&b.body, &b_asks, join, cx) {
            Ok(o) => o,
            Err(e) => return kept(e),
        };
        let grown = match crate::apex::capped(&b.body, &b_asks, join, grown, cx) {
            Ok(o) => o,
            Err(e) => return kept(e),
        };
        work = work.saturating_add(grown.report.work);
        cavity = match solid_boolean(&cavity, &grown.body, BooleanOp::Subtract, cx) {
            Ok(d) => {
                work = work.saturating_add(d.report.work);
                d.body
            }
            Err(e) => return kept(OffsetError::Boolean(e)),
        };
    }
    let done = match solid_boolean(body, &cavity, BooleanOp::Subtract, cx) {
        Ok(d) => d,
        Err(e) => return kept(OffsetError::Boolean(e)),
    };
    Ok(Some(Done::new(
        done.body,
        done.changes,
        Report::empty(work.saturating_add(done.report.work)),
    )))
}
