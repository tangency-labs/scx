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
//! A hollow round (a cylinder with its material outside) tangent to a notch's wall is of the
//! notch too (row `PF6814`): the round end of a slot, or a fillet at its floor. The tangent
//! edge is smooth in `B` as in the body, and both offsets keep it so. A notch joined so whose
//! deletion refuses is not split off, as a pocket is not.
//!
//! **A landed floor** (row `PF5723`). Where a slot's moved floor lands on the face below it, or
//! passes it, the split is chosen up front for that feature alone ([`cavity_less`],
//! `crate::landing`); the rest of the body keeps the ordinary offset and its gate.
//!
//! **Where.** Otherwise it is tried only where the shell's offset refuses with `TopologyChanges` and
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
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, Face, FaceId, FaceSide};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_surface::Surface;

use crate::error::{OffsetError, OffsetUnsupported, ShellWhy};
use crate::join::{Join, Offset, offset_body_by, offset_faces_opened};
use crate::landing::Landed;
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
#[derive(Clone)]
pub(crate) struct Feature {
    faces: Vec<FaceId>,
    through: bool,
}

impl Feature {
    /// Its faces.
    pub(crate) fn faces(&self) -> &[FaceId] {
        &self.faces
    }

    /// A feature of `faces`, for a test that names its own.
    #[cfg(test)]
    pub(crate) fn of(faces: Vec<FaceId>) -> Self {
        Self {
            faces,
            through: false,
        }
    }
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

/// Whether `face` is a cylinder with its material outside: a hollow round.
fn hollow_round(face: Face<'_>) -> bool {
    let Surface::Cylinder(c) = face.surface() else {
        return false;
    };
    let away = if c.sense().sign() > 0.0 {
        FaceSide::Front
    } else {
        FaceSide::Back
    };
    let solid = |side| face.shell(side).region().is_solid();
    solid(away) && !solid(away.other())
}

/// The notches of `body` among faces no pocket took (module docs, **Notches**): each set of
/// two or more faces joined by edges concave along their whole length, or tangent along it to a
/// hollow round, every edge it shares
/// with the rest of the body convex along its whole length, with something of the body left
/// beside it. Each is a feature that leaves the body across several faces, so a deletion that
/// refuses declines the split (as a through feature's), but for one a tangent edge joins.
fn notches(body: &Brep, taken: &BTreeSet<FaceId>, cx: &Cx<'_>) -> Vec<Feature> {
    let mut budget = Budget::unlimited();
    // Each edge's side, asked once; `None` where it is not read. Convex bounds a notch, concave
    // joins one, tangent joins one at a hollow round; any other answer does neither.
    let mut seen: BTreeMap<EdgeId, Option<ConvexAlong>> = BTreeMap::new();
    let mut along = |e: EdgeId| {
        *seen
            .entry(e)
            .or_insert_with(|| convex_along(body, e, EFF_ZERO_RAD, &mut budget, cx.stop).ok())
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
        let mut smooth = false;
        while let Some(g) = stack.pop() {
            let Some(gf) = body.face(g) else { continue };
            for u in gf.uses() {
                let e = u.edge();
                for x in e.fins() {
                    if x.face == g || piece.contains(&x.face) {
                        continue;
                    }
                    let turns = along(e.id());
                    let tangent = turns == Some(ConvexAlong::Tangent)
                        && (hollow_round(gf) || body.face(x.face).is_some_and(hollow_round));
                    if tangent || turns == Some(ConvexAlong::Concave) {
                        smooth |= tangent;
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
            || !rim.iter().all(|&e| along(e) == Some(ConvexAlong::Convex))
        {
            continue;
        }
        found.push(Feature {
            faces: piece.into_iter().collect(),
            through: !smooth,
        });
    }
    found
}

/// The inward shell of `body` by the wall `thickness` (negative), built as the body less
/// its feature split's cavity ([`cavity`]). `None` where the body has no feature, or a step
/// refuses (the caller's refusal stands). A stop, an exhausted budget or a defect is returned.
///
/// # Errors
///
/// [`OffsetError::Stopped`], an exhausted budget and a defect from any step.
pub(crate) fn shell_by_features(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let Some(inner) = cavity(body, opened, thickness, join, cx)? else {
        return Ok(None);
    };
    let done = match solid_boolean(body, &inner.body, BooleanOp::Subtract, cx) {
        Ok(d) => d,
        Err(e) => return kept(OffsetError::Boolean(e)),
    };
    // Every step's report stands in the shell's (row `PF3482`).
    let report = inner.report.kind().then(done.report.kind());
    Ok(Some(Done::new(done.body, done.changes, report)))
}

/// The whole inward offset of `body` by `thickness` (negative), every face asked at that
/// distance (the pin's solid inset, `OffsetExecutive::do_solid_offset`), by the feature split
/// (row `PF5321`): the split's cavity, `A`'s inward offset less each pocket's material grown
/// out, is the eroded body itself, the points at least the wall inside it. The pin's merge
/// keeps the regions of its raw offset that are cavity (`inset_cavities`, solidcraft#33641);
/// the split has no other region to drop (a hole's offset reaching past a corner of the
/// body's inset leaves no lump past the corner). `None` as for [`shell_by_features`].
///
/// # Errors
///
/// [`OffsetError::Stopped`], an exhausted budget and a defect from any step.
pub(crate) fn inset_by_features(
    body: &Brep,
    thickness: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    cavity(body, &BTreeSet::new(), thickness, join, cx)
}

/// A step's refusal (a geometric refusal or an unsupported case) as the split's decline
/// (`None`); a stop, an exhausted budget and a defect, wrapped at any depth (a Boolean's or a
/// local edit's inside the offset's), returned, a stop as [`OffsetError::Stopped`] (row
/// `PF5346`).
fn kept<T>(e: OffsetError) -> Result<Option<T>, OffsetError> {
    match e.kind() {
        ErrorKind::Refused | ErrorKind::Unsupported => Ok(None),
        ErrorKind::Cancelled => Err(OffsetError::Stopped),
        ErrorKind::Exhausted | ErrorKind::Defect => Err(e),
    }
}

/// The cavity of `body`'s inward shell by the wall `thickness` (negative), open through
/// `opened`: `A`'s inward offset (open through `opened`) less `B`'s outward offset (module
/// docs), as one result on `body` (the pockets' deletion, `A`'s offset and the subtractions,
/// every step's report kept). `None` where the body has no feature, or a step refuses. A stop,
/// an exhausted budget or a defect is returned.
fn cavity(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    if thickness.mm() >= 0.0 {
        return Ok(None);
    }
    // A feature with an open face is no feature of the shell: its faces are the wall's.
    let found = pockets(body, cx);
    // The pockets' convexity reads give up on a stop as on an undecided edge; a stop set
    // while they ran is the split's (row `PF5346`), not a decline.
    if cx.stop.is_set() {
        return Err(OffsetError::Stopped);
    }
    let Some(found) = found else {
        return Ok(None);
    };
    let pieces: Vec<Feature> = found
        .into_iter()
        .filter(|p| p.faces.iter().all(|f| !opened.contains(f)))
        .collect();
    match split(body, opened, thickness, join, pieces, &[], cx) {
        Ok(made) => Ok(Some(made)),
        Err(Unsplit::NoFeature) => Ok(None),
        Err(Unsplit::Step(e)) => kept(e),
        // Never the body returned whole, and returned, not declined: the route after the split
        // returns the body whole (row PF6018).
        Err(Unsplit::Empty) => Err(OffsetError::NoSolid),
    }
}

/// Why [`split`] made no cavity.
enum Unsplit {
    /// There is no feature to split off.
    NoFeature,
    /// A step refused, stopped, ran out or failed.
    Step(OffsetError),
    /// Every step was made and nothing of the cavity stays.
    Empty,
}

impl From<OffsetError> for Unsplit {
    fn from(e: OffsetError) -> Self {
        Self::Step(e)
    }
}

/// The cavity of `body`'s inward shell by `thickness` (negative), open through `opened`, split
/// off the features `landed` (`crate::landing`): every other feature stays in `A`, whose
/// cavity is made as that body's own is, by its offset through the ordinary gate, or by the
/// split of its features where that changes topology. The split was chosen from the body, so there is no other
/// route after it: whatever a step refuses is the shell's refusal.
///
/// # Errors
///
/// [`OffsetError::NoSolid`] where nothing of the cavity stays;
/// [`ShellWhy::LandedCut`] where a made offset comes near a landed feature's grown material on a
/// face it does not own ([`Landed::apart`]); [`ShellWhy::OpeningLost`] where a deletion takes an
/// open face; otherwise the refusal of the step, a stop as [`OffsetError::Stopped`].
pub(crate) fn cavity_less(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    landed: &[Landed],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let pieces = landed.iter().map(|l| l.feature.clone()).collect();
    split(body, opened, thickness, Join::Extend, pieces, landed, cx).map_err(|e| match e {
        Unsplit::Step(e) if e.kind() == ErrorKind::Cancelled => OffsetError::Stopped,
        Unsplit::Step(e) => e,
        Unsplit::NoFeature | Unsplit::Empty => OffsetError::NoSolid,
    })
}

/// [`cavity`] less the features `pieces`; `landed` are those of them chosen up front
/// ([`cavity_less`]), empty where the offset's refusal chose the split.
fn split(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    join: Join,
    pieces: Vec<Feature>,
    landed: &[Landed],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, Unsplit> {
    let delete = |faces: &[FaceId], cx: &mut Cx<'_>| {
        scx_local::delete_faces(body, faces, cx).map_err(OffsetError::Local)
    };
    // Each pocket's deletion alone, kept for its material; a piece whose deletion refuses is
    // not a pocket, but for a landed one, which was chosen. A through feature whose deletion refuses would stay in `A`, whose offset
    // then meets the same change of topology: the split declines at once.
    let mut alone = Vec::new();
    for piece in pieces {
        match delete(&piece.faces, cx) {
            Ok(one) => alone.push((piece.faces, one)),
            Err(e) if piece.through || !landed.is_empty() => return Err(e.into()),
            Err(e) => {
                kept::<()>(e)?;
            }
        }
    }
    if alone.is_empty() {
        return Err(Unsplit::NoFeature);
    }
    let all_faces: Vec<FaceId> = alone.iter().flat_map(|(p, _)| p.iter().copied()).collect();
    let filled = delete(&all_faces, cx)?;
    // The open faces are kept by the deletions (a feature's rim face loses only that loop).
    if let Some(&face) = opened.iter().find(|&&o| filled.body.face(o).is_none()) {
        return Err(refused(ShellWhy::OpeningLost { face }));
    }
    let filled: Done<Offset> = filled.kind();
    // perf: per pocket a deletion, a Boolean, an offset and a Boolean, and one offset of `A`
    // (and for a shell a Boolean), against the one offset (and Boolean) of the own route;
    // taken only where that route refused (`TopologyChanges`) or is known to (`crate::landing`).
    let a = &filled.body;
    let a_asks: Vec<(FaceId, Length)> = a
        .faces()
        .map(Face::id)
        .filter(|f| !opened.contains(f))
        .map(|f| (f, thickness))
        .collect();
    // A rib the wall closes: `A`'s offset loses its crest and walls, so where `A` is proved to be
    // the union of its faces' sides that union is its cavity, chosen from its planes with no
    // offset tried.
    // perf: the reading's Booleans, only on a body with such a rib beside a landed cut.
    let read = if !landed.is_empty()
        && join == Join::Extend
        && crate::landing::rib_closes(a, opened, -thickness.mm())
    {
        crate::terms::cavity(a, opened, thickness.mm(), cx)?
    } else {
        None
    };
    let whole = match read {
        Some(made) => Ok(made),
        None => offset_faces_opened(a, &a_asks, opened, join, cx).map(|o| o.done),
    };
    let inner = match whole {
        Ok(o) => crate::apex::capped(a, &a_asks, join, o, cx)?,
        // Owed::ScxRetry (RD54): `A` without its landed cut is a body as any other, and where its
        // other features break through its offset its cavity is their split, taken on that
        // refusal as it is for the shell of `A` alone. The landed cut has no second route.
        Err(e @ OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. }))
            if !landed.is_empty() =>
        {
            let other = cavity(a, opened, thickness, join, cx)?;
            let made = other.ok_or(Unsplit::Step(e))?;
            cx.scratch.owe(Owed::ScxRetry, None);
            made
        }
        Err(e) => return Err(e.into()),
    };
    let mut made = filled.then(inner);
    if let Some(l) = landed
        .iter()
        .find(|l| !l.apart(&made.body, &made.changes, -thickness.mm()))
    {
        return Err(refused(ShellWhy::LandedCut { face: l.floor }));
    }
    let out = Length::from_mm(-thickness.mm());
    // Each pocket grown alone: grown pockets may run into each other, which their union
    // (taken here as one subtraction after another) settles.
    for (_, one) in alone {
        made.report.extend(one.report.kind());
        let b = solid_boolean(&one.body, body, BooleanOp::Subtract, cx)
            .map_err(OffsetError::Boolean)?;
        made.report.extend(b.report.kind());
        let b_asks: Vec<(FaceId, Length)> = b.body.faces().map(|f| (f.id(), out)).collect();
        let grown = offset_body_by(&b.body, &b_asks, join, cx)?;
        let grown = crate::apex::capped(&b.body, &b_asks, join, grown, cx)?;
        made.report.extend(grown.report);
        let less = solid_boolean(&made.body, &grown.body, BooleanOp::Subtract, cx)
            .map_err(OffsetError::Boolean)?;
        made = made.then(less.kind());
    }
    // The identity's cavity is empty: the grown pockets cover the body's inward offset, so
    // the walls cross everywhere and no cavity stays (a cup whose floor and walls are both
    // thinner than twice the wall, row PF6018). The shell has no cavity to cut.
    if !made.body.regions().any(scx_brep::Region::is_solid) {
        return Err(Unsplit::Empty);
    }
    Ok(made)
}

/// The shell's refusal `why`, as a step's.
fn refused(why: ShellWhy) -> Unsplit {
    Unsplit::Step(OffsetError::Unsupported(OffsetUnsupported::Shell(why)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_boolean::{BooleanError, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_local::LocalError;
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};

    use super::*;
    use crate::error::OffsetDefect;

    fn mm(v: f64) -> Length {
        Length::from_mm(v)
    }

    /// The block 40 x 30 x 20 less a blind hole r 5 about (6.5, 6.5) from z = 10 up (the pin's
    /// #33798 case, `tests/sc_repin_c12_inset.rs`).
    fn holed(cx: &mut Cx<'_>) -> Brep {
        let blk = scx_make::block(&Frame::WORLD, [40.0, 30.0, 20.0].map(mm), cx)
            .unwrap()
            .body;
        let at = Frame::new(Point3::new(6.5, 6.5, 10.0), Vec3::Z, Vec3::X).unwrap();
        let hole = scx_make::cylinder(&at, mm(5.0), mm(20.0), cx).unwrap().body;
        boolean(&blk, &hole, BooleanOp::Subtract, cx).unwrap().body
    }

    /// Row PF5346: a step's geometric refusal or unsupported case declines the split; a stop,
    /// an exhausted budget and a defect are returned however deep they are wrapped (a
    /// Boolean's cancellation inside a local edit is a stop, not a decline).
    #[test]
    fn a_refusal_declines_the_split_and_a_stop_running_out_or_defect_is_returned() {
        let declined = |e: OffsetError| matches!(kept::<()>(e), Ok(None));
        assert!(declined(OffsetError::NoSolid));
        assert!(declined(OffsetError::Unsupported(
            OffsetUnsupported::TopologyChanges {
                faces: Vec::new(),
                cause: None
            }
        )));
        let kind = |e: OffsetError| kept::<()>(e).err().map(|e| e.kind());
        for stop in [
            OffsetError::Stopped,
            OffsetError::Boolean(BooleanError::Cancelled),
            OffsetError::Local(LocalError::Stopped),
            OffsetError::Local(LocalError::Boolean(BooleanError::Cancelled)),
        ] {
            assert!(
                matches!(kept::<()>(stop.clone()), Err(OffsetError::Stopped)),
                "{stop:?}"
            );
        }
        for (e, want) in [
            (OffsetError::Exhausted, ErrorKind::Exhausted),
            (
                OffsetError::Boolean(BooleanError::Exhausted { limit: 1 }),
                ErrorKind::Exhausted,
            ),
            (
                OffsetError::Local(LocalError::Boolean(BooleanError::Exhausted { limit: 1 })),
                ErrorKind::Exhausted,
            ),
            (
                OffsetError::Defect(OffsetDefect::Geometry),
                ErrorKind::Defect,
            ),
        ] {
            assert_eq!(kind(e.clone()), Some(want), "{e:?}");
        }
    }

    /// Row PF5346: a body with no feature declines the split (the caller's refusal stands).
    #[test]
    fn a_body_with_no_feature_declines_the_split() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let blk = scx_make::block(&Frame::WORLD, [40.0, 30.0, 20.0].map(mm), cx)
            .unwrap()
            .body;
        assert!(matches!(
            inset_by_features(&blk, mm(-2.0), Join::Round, cx),
            Ok(None)
        ));
    }

    /// Row PF5346: a stop set while the split runs ends it as a stop, not a decline that
    /// would leave the join's refusal standing.
    #[test]
    fn a_stop_inside_the_split_is_returned() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let body = holed(&mut plain.cx(&doc));
        let stop = Stop::new();
        stop.set();
        let cx = &mut plain.cx_stopping(&doc, &stop);
        assert!(matches!(
            inset_by_features(&body, mm(-2.0), Join::Round, cx),
            Err(OffsetError::Stopped)
        ));
    }
}
