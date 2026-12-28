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
//! the shell is the body less the cavity, by the Boolean. A pocket's walls are offset by the wall
//! and by nothing else, `B`'s caps by the wall or not at all (**Caps** below), and no new constant is
//! used.
//!
//! **The pockets.** A pocket is the faces reached across one loop of a face `F`, flooding
//! without crossing `F`. It counts only when every edge it shares with the rest of the body
//! lies on that loop, the loop is not proved `F`'s outer one (deleting what lies across that leaves
//! `F` no boundary: read as a pocket, a block's sides took the bores in them along, row `PF7865`), every such
//! edge is convex along its whole length (the pocket opens
//! through `F`; a boss's rim is concave), something of the body stays beside `F`, and the
//! pocket's deletion closes: it drops that loop from `F` (`scx_local`'s loop drop). A piece
//! whose deletion refuses (the rest of a body beyond its rim) is not a pocket. `B` is `A \ body`, by one Boolean whatever the number of pockets (row
//! `PF7690`). Its lumps are each grown alone and taken off the cavity in turn, so grown pockets
//! that run into each other (six holes on a ring) need no union of their own. A lump is a
//! piece of space, not a pocket: pockets whose materials share a face are one lump, and the
//! identity asks only that the lumps together are `B`, so none is matched to a pocket.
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
//! where `A`'s moved faces meet `B`'s moved walls. A notch whose deletion refuses
//! stays in `A`, as a through feature does. The pin's merge builds such a body with the notch's
//! back wall inset ended at the round's step under the opening, a wall thinner than asked
//! there (docs/12 `shell-notch-wall-ends-at-step`); the split carries it up to the opening.
//! A hollow round (a cylinder with its material outside) tangent to a notch's wall is of the
//! notch too (row `PF6814`): the round end of a slot, or a fillet at its floor. The tangent
//! edge is smooth in `B` as in the body, and both offsets keep it so. A notch joined so whose
//! deletion refuses is not split off, as a pocket is not.
//!
//! **Caps** (rows `PF9004`, `PF10155`). A lump's faces are the pockets' own walls and its caps,
//! where the pockets open through `A`. A cap that moves out by the wall takes too much at a sharp
//! corner of the pocket: the mitre, longer than the wall, runs on past the cap into whatever of `A`
//! stands beside it (a boss's column). And a pad's side cut by a slot's round end would pass the
//! tangent edge from the end onto the flat wall. A closed flat cap that no wall leans past stays
//! ([`resting`]). No wall comes out thinner for it: let a point of `A`'s inset outside the grown
//! lump be nearer than the wall `t` to `B`. Its nearest point is on no closed cap, such a cap
//! being `A`'s boundary, which the inset is `t` from; so it is on a pocket's wall, on an open
//! cap, or on a join of these, and the way to it crosses the plane of a cap that stayed, so that
//! it leans past that cap, by an angle `a`. The cap's rim is on `A`'s boundary too, `t` or more
//! from the point, so the point is `t cos a` or more from the nearest one: at the most that way
//! may lean, [`EFF_ZERO_RAD`], that is `t` less `t a^2 / 2`, 1.5e-12 of `t`. At a join the way is
//! any combination of the normals and may lean far more than each, so the joins are asked too
//! (`crate::caps`). Any other cap moves, which covers every such point: a wall that leans out
//! under the cap, with a ramp of `A` rising beside the rim, needs it, and so does a sloping
//! opening beside a level cap.
//!
//! The cap of an open face moves too, to run past the opening, but for a step's: where the lump
//! runs on past the plane of the one open face (row `PF10193`), a cap moved out would pass the
//! tangent edge as above. It stays by the same reading of walls and joins, and only its rim needs
//! a reason of its own, as the inset is not `t` from an open face. Let a point of the inset be past
//! the plane and nearer than `t` to the rim. The way from it to the rim meets `A`'s boundary at a
//! closed face, or ends on an edge the open face shares with a closed one, as the open face has `A`
//! behind it alone; and the inset is `t` or more from every closed face. With a second open face
//! the way could leave `A` there, so the cap moves.
//!
//! **A side in pieces** (rows `PF10193`, `PF10232`). A pocket that cuts a face in two leaves pieces
//! that the filling joins again. A face of `A` is open where an open piece went into it, by the
//! deletion's own changes ([`Sides`]). A closed piece of such a face still has its wall, which is
//! taken off the cavity as one more lump ([`Piece::wall`]): the prism over the piece, inwards by the
//! wall `t`. It ends with the piece at a pocket's rim and at any other convex edge. A point of the
//! cavity past such an edge, less than `t` behind the piece's plane, leaves `A` on its way straight
//! to that plane: at a closed face it is within `t` of that face and no point of the cavity, and at
//! a pocket's mouth the grown lump has it. An open neighbour there has to be flat and not lean out
//! over the prism's end. At a concave edge the piece's moved plane runs on to the neighbour's, so
//! the prism does by `t`, which holds for a closed flat neighbour square to the piece.
//!
//! Nor does the prism take more than the piece's wall, however near another part of the body
//! stands. From a point of the cavity in the prism go straight to the piece, from one in a foot
//! first square to the neighbour. A way inside `A` is through the piece's own material. One that
//! leaves `A` leaves it by an open face that looks the same way, inside the prism or what the
//! foot added to it, as a closed face would be within `t`. Where an open face may do that the piece
//! is refused by name ([`Reach`]). What a foot adds is read from the prism as made, for it runs on
//! past the ends of the foot's edge, to the plane of a leaning end or the moved side of the next
//! foot ([`Piece::added`]). From the corner of two feet the way square to the one leads into what
//! the other adds, and from there square to that one. Past a leaning end that stays the way leaves
//! the prism with `A` going on, but the point is behind both moved planes, the piece's and the
//! neighbour's, whose corner runs on to that end as in the body's own offset.
//!
//! An open face is told apart from such a part along one tested direction, square to a side of the
//! part, by the face's extent there. The rim's own faces share planes with those sides, so touching
//! counts as apart, and so does an overlap of the two extents by up to a zone, the body's
//! resolution, within which two places are one. An opening that overlaps so may be narrowed by that
//! much and is not closed. The piece's own part is read before its wall is made, a foot's from the
//! wall once made and before it is taken off. Any other piece is refused by name.
//!
//! **A landed floor** (row `PF5723`). Where a slot's moved floor lands on the face below it, or
//! passes it, the split is chosen up front for that feature alone ([`cavity_less`],
//! `crate::landing`); the rest of the body keeps the ordinary offset and its gate.
//!
//! **Bores that meet** (row `PF7690`). Where two grown bores are proved to overlap inside `A`'s
//! inset ([`bores_meet`]), the split is the shell's only route, chosen before any offset. The
//! overlap is the reason: two pieces taken off the cavity share space, which the offset face by
//! face does not settle and the subtractions do. It is not a proof that their walls cross.
//!
//! **Bores that break out** (row `PF7689`). Where the cavity's source has its used up rounds taken
//! off (`crate::drop`) and a grown bore is found to pass a sunk wall ([`breaks_out`]), the split is
//! that source's only route, chosen before any offset: the point found lies on the wall's offset and
//! in the grown material of a plain bore, a feature with no open face, so the offsets' faces no
//! longer meet as the body's do. The identity above needs no such reason, so the choice decides which route is asked and never what is right.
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
//! row PF1491. There each piece of a side is offset, or left open, as the face it is.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_boolean::{BooleanOp, NoItems};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Face, FaceId, FaceSide, Origin, PartError, RegionId, UvSide,
};
use scx_local::{LocalDefect, LocalError};
use scx_make::{MakeError, Span, extrude};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;
use scx_surface::Surface;

use crate::caps::{Walls, Work as CapWork};
use crate::consumed::extent_from;
use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported, ShellWhy};
use crate::join::{Join, Offset, offset_body_by, offset_faces_opened, plane_loops_reading};
use crate::landing::Landed;
use crate::shell::{Outer, Shelled, solid_boolean};
use crate::thin::outward_plane;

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
            // A proved outer loop cannot start this pocket flood: the face stays, and needs it.
            if lp.record().is_outer(f.surface()) == Some(true) {
                continue;
            }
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
pub(crate) fn hollow_round(face: Face<'_>) -> bool {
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

/// Whether `face` is a cylinder with its material inside: a boss, or the round of a convex edge.
/// The surface's sense alone does not tell: a cut keeps its tool's, with the solid on the other
/// side.
pub(crate) fn full_round(face: Face<'_>) -> bool {
    let solid = |side| face.shell(side).region().is_solid();
    matches!(face.surface(), Surface::Cylinder(_))
        && solid(FaceSide::Front) != solid(FaceSide::Back)
        && !hollow_round(face)
}

/// The notches of `body` among faces no pocket took (module docs, **Notches**): each set of
/// two or more faces joined by edges concave along their whole length, or tangent along it to a
/// hollow round, every edge it shares
/// with the rest of the body convex along its whole length, with something of the body left
/// beside it. Each is a feature that leaves the body across several faces, so one
/// whose deletion refuses stays in `A` (as a through feature does).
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
    outer: Outer<'_>,
    thickness: Length,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let Some(inner) = cavity(body, opened, thickness, join, cx)? else {
        return Ok(None);
    };
    let done = match solid_boolean(outer.body, &inner.body, BooleanOp::Subtract, cx) {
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
pub(crate) fn cavity(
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
        Err(Unsplit::Named(why)) => Err(OffsetError::Unsupported(OffsetUnsupported::Shell(why))),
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
    /// A refusal the caller gives by its own name.
    Named(ShellWhy),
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
        Unsplit::Named(why) => OffsetError::Unsupported(OffsetUnsupported::Shell(why)),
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
        scx_local::delete_picks_alone(body, faces, cx).map_err(OffsetError::Local)
    };
    // Each pocket's deletion alone, for whether it closes; a piece whose deletion refuses is no
    // feature to split off and stays in `A`, but for a landed one, which was chosen. A through
    // feature stays so too (row PF7833: a bore through a boss that has no filling, beside the
    // notch that crosses the wall): where it is the one that breaks through, `A`'s offset
    // meets the same change of topology and the split declines there.
    // perf: PF7833: such a body, refused as before, pays the other features' deletions and
    // `A`'s offset first; with no other feature it still declines at once.
    let mut alone: Vec<Vec<FaceId>> = Vec::new();
    let mut deleted = Report::<NoItems>::empty(0);
    for piece in pieces {
        match delete(&piece.faces, cx) {
            Ok(one) => {
                alone.push(piece.faces);
                deleted.extend(one.report.kind());
            }
            Err(e) if !landed.is_empty() => return Err(e.into()),
            Err(e) => {
                kept::<()>(e)?;
            }
        }
    }
    if alone.is_empty() {
        return Err(Unsplit::NoFeature);
    }
    let all_faces: Vec<FaceId> = alone.into_iter().flatten().collect();
    let filled = delete(&all_faces, cx)?;
    let gone: BTreeSet<FaceId> = all_faces.into_iter().collect();
    let sides = Sides::of(body, &filled.changes, opened, &gone)?;
    // perf: a prism, an offset and a Boolean for each closed piece of a side open in part, and
    // nothing for any other body.
    let wall = -thickness.mm();
    let (walls, scanned) = cx.own_budget(|budget, cx| {
        let work = &mut CapWork {
            budget,
            stop: cx.stop,
        };
        let mut walls: Vec<Done<Offset>> = Vec::new();
        for piece in sides.pieces(body, opened, &gone, &filled.body, wall, work)? {
            walls.push(piece.wall((&filled.body, &sides), wall, work, cx)?);
        }
        Ok::<_, Unsplit>((walls, budget.used()))
    })?;
    // From here on the faces are the filled body's.
    let opened = &sides.open;
    let filled: Done<Offset> = filled.kind();
    // perf: per pocket a deletion, an offset and a Boolean, one Boolean for the pockets'
    // material and one offset of `A` (and for a shell a Boolean), against the one offset (and
    // Boolean) of the own route; taken only where that route refused (`TopologyChanges`) or is
    // known to (`crate::landing`, [`bores_meet`]).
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
    let material = solid_boolean(a, body, BooleanOp::Subtract, cx).map_err(OffsetError::Boolean)?;
    let mut made = filled.then(inner);
    if let Some(l) = landed
        .iter()
        .find(|l| !l.apart(&made.body, &made.changes, -thickness.mm()))
    {
        return Err(refused(ShellWhy::LandedCut { face: l.floor }));
    }
    let out = Length::from_mm(-thickness.mm());
    // The pockets' material, and each lump of it grown alone: grown lumps may run into each
    // other, which their union (taken here as one subtraction after another) settles.
    made.report.extend(deleted.kind());
    made.report.extend(Report::empty(scanned));
    made.report.extend(material.report.kind());
    let lumps: Vec<RegionId> = material.body.lumps().collect();
    for &lump in &lumps {
        let (b, _) = material.body.part(&[lump], cx.doc).map_err(parted)?;
        let stay = resting(&b, &material.changes, opened, out, cx)?;
        let b_asks: Vec<(FaceId, Length)> = b
            .faces()
            .map(Face::id)
            .filter(|f| !stay.contains(f))
            .map(|f| (f, out))
            .collect();
        let grown = offset_body_by(&b, &b_asks, join, cx)?;
        let grown = crate::apex::capped(&b, &b_asks, join, grown, cx)?;
        made.report.extend(grown.report);
        let less = solid_boolean(&made.body, &grown.body, BooleanOp::Subtract, cx)
            .map_err(OffsetError::Boolean)?;
        made = made.then(less.kind());
    }
    for wall in walls {
        made.report.extend(wall.report);
        let less = solid_boolean(&made.body, &wall.body, BooleanOp::Subtract, cx)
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

/// The open faces of the filled body, told by the body's faces that went into each (module docs,
/// **A side in pieces**).
struct Sides {
    /// The filled body's faces that an open face of the body went into.
    open: BTreeSet<FaceId>,
    /// The body's closed faces that went into one of those too.
    closed: Vec<FaceId>,
}

impl Sides {
    /// The sides of the body that `filled` made from `body` by deleting its faces `gone`, with
    /// `opened` of `body` open.
    fn of(
        body: &Brep,
        filled: &Changes,
        opened: &BTreeSet<FaceId>,
        gone: &BTreeSet<FaceId>,
    ) -> Result<Self, Unsplit> {
        let mut open = BTreeSet::new();
        for &face in opened {
            let kept = filled.faces.kept(face);
            if kept.is_empty() {
                return Err(refused(ShellWhy::OpeningLost { face }));
            }
            open.extend(kept);
        }
        let mut closed = Vec::new();
        if !open.is_empty() {
            closed.extend((body.faces().map(Face::id)).filter(|f| {
                !opened.contains(f)
                    && !gone.contains(f)
                    && filled.faces.kept(*f).iter().any(|k| open.contains(k))
            }));
        }
        Ok(Self { open, closed })
    }

    /// The closed pieces of `body` read for walls `t` thick, `a` the filled body, all on the one
    /// budget of `work`.
    ///
    /// # Errors
    ///
    /// The first piece's of [`Piece::read`].
    fn pieces<'a>(
        &self,
        body: &'a Brep,
        opened: &BTreeSet<FaceId>,
        gone: &BTreeSet<FaceId>,
        a: &Brep,
        t: f64,
        work: &mut CapWork<'_>,
    ) -> Result<Vec<Piece<'a>>, Unsplit> {
        (self.closed.iter())
            .map(|&f| Piece::read(body, f, opened, gone, (a, self), t, work))
            .collect()
    }

    /// Whether every open face of the filled body `a` is [`Reach::free_of`] `part`.
    fn clear_of(
        &self,
        a: &Brep,
        part: &Reach,
        zone: f64,
        work: &mut CapWork<'_>,
    ) -> Result<bool, OffsetError> {
        for f in self.open.iter().filter_map(|&f| a.face(f)) {
            pay(work, 1)?;
            if !part.free_of(f, zone, work)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// A closed face of the body that the filling joined to an open one, read for its wall (module
/// docs, **A side in pieces**).
struct Piece<'a> {
    face: Face<'a>,
    /// The body's resolution.
    res: Resolution,
    /// Its outward normal.
    normal: Vec3,
    /// The edges its wall runs on past, by loop and use.
    feet: Vec<Vec<Option<Foot>>>,
}

/// A concave edge of a piece, where its wall runs on to the neighbour's.
#[derive(Clone, Copy)]
struct Foot {
    /// The edge's ends.
    ends: [Point3; 2],
    /// The outward normal of the neighbour.
    out: Vec3,
}

/// A convex part of a piece's wall from which a way along `to` leads to the piece, or nearer to
/// it: the span along each of some directions, measured from `at`.
struct Reach {
    at: Point3,
    to: Vec3,
    spans: Vec<(Vec3, [f64; 2])>,
}

impl Reach {
    /// Whether the open face `f` is shown to let no such way into another opening: it does not look
    /// along `to`, or along one of the directions it ends at the part's side, give or take a zone
    /// (module docs, **A side in pieces**).
    fn free_of(&self, f: Face<'_>, zone: f64, work: &mut CapWork<'_>) -> Result<bool, OffsetError> {
        if outward_plane(f).is_some_and(|(_, m)| m.dot(self.to) <= EFF_ZERO_RAD) {
            return Ok(true);
        }
        for &(u, [from, to]) in &self.spans {
            if span_of(f, self.at, u, work)?
                .is_some_and(|[lo, hi]| hi <= from + zone || lo >= to - zone)
            {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// A look at the stop, and `units` of the budget.
fn pay(work: &mut CapWork<'_>, units: u64) -> Result<(), OffsetError> {
    work.stop.check().map_err(|_| OffsetError::Stopped)?;
    (work.budget.charge(units)).map_err(|_| OffsetError::Exhausted)
}

/// [`extent_from`], paid for by the edges and control points it reads.
fn span_of(
    f: Face<'_>,
    from: Point3,
    u: Vec3,
    work: &mut CapWork<'_>,
) -> Result<Option<[f64; 2]>, OffsetError> {
    let net = match f.surface() {
        Surface::Nurbs(s) => s.points().points().len(),
        _ => 0,
    };
    let read = f.loops().map(|l| l.uses().len()).sum::<usize>() + net;
    pay(work, u64::try_from(read).unwrap_or(u64::MAX))?;
    Ok(extent_from(f, from, u).map(|(lo, hi)| [lo, hi]))
}

impl<'a> Piece<'a> {
    /// Reads the closed face `piece` of `body` for a wall `t` thick; `a` is the filled body and
    /// `sides` its open faces.
    ///
    /// # Errors
    ///
    /// [`Unsplit::Named`] where the face is not flat, an edge of it is neither convex nor a concave
    /// one with a closed flat face square to it, an open neighbour is not flat or leans out over
    /// the wall, or an open face of `a` may let the wall into another opening. A spent budget, a
    /// stop and a defect as such.
    fn read(
        body: &'a Brep,
        piece: FaceId,
        opened: &BTreeSet<FaceId>,
        gone: &BTreeSet<FaceId>,
        (a, sides): (&Brep, &Sides),
        t: f64,
        work: &mut CapWork<'_>,
    ) -> Result<Self, Unsplit> {
        let named = || Unsplit::Named(ShellWhy::OpeningLost { face: piece });
        let face = body.face(piece).ok_or_else(named)?;
        let (at, n) = outward_plane(face).ok_or_else(named)?;
        let Surface::Plane(plane) = face.surface() else {
            return Err(named());
        };
        let mut spans = vec![(n, [-t, 0.0])];
        for u in [plane.frame().x().as_vec(), plane.frame().y().as_vec()] {
            spans.push((u, span_of(face, at, u, work)?.ok_or_else(named)?));
        }
        let zone = body.resolution().zone().mm();
        let behind = Reach { at, to: n, spans };
        if !sides.clear_of(a, &behind, zone, work)? {
            return Err(named());
        }
        let mut feet = Vec::new();
        for lp in face.loops() {
            let mut of = Vec::new();
            for u in lp.uses() {
                let edge = u.edge();
                let mut others = edge.fins().map(|f| f.face).filter(|&f| f != piece);
                let (Some(other), None) = (others.next(), others.next()) else {
                    return Err(named());
                };
                let turn = convex_along(body, edge.id(), EFF_ZERO_RAD, work.budget, work.stop)
                    .map_err(|e| match e.kind() {
                        ErrorKind::Refused | ErrorKind::Unsupported => named(),
                        ErrorKind::Exhausted => OffsetError::Exhausted.into(),
                        ErrorKind::Cancelled => OffsetError::Stopped.into(),
                        ErrorKind::Defect => OffsetError::Defect(OffsetDefect::Query(e)).into(),
                    })?;
                let beside = body.face(other).and_then(outward_plane).map(|(_, m)| m);
                let open = opened.contains(&other);
                match (turn, beside) {
                    (ConvexAlong::Convex, _) if !open => of.push(None),
                    (ConvexAlong::Convex, Some(m)) if m.dot(n) <= EFF_ZERO_RAD => of.push(None),
                    (ConvexAlong::Concave, Some(m))
                        if !open && !gone.contains(&other) && m.dot(n).abs() <= EFF_ZERO_RAD =>
                    {
                        of.push(Some(Foot {
                            ends: [edge.start().point(), edge.end().point()],
                            out: m,
                        }));
                    }
                    _ => return Err(named()),
                }
            }
            feet.push(of);
        }
        Ok(Self {
            face,
            res: body.resolution(),
            normal: n,
            feet,
        })
    }

    /// The wall `t` thick behind the piece: the prism over it, inwards, run on by `t` past each of
    /// its feet, with `a` and `sides` as for [`Piece::read`].
    ///
    /// # Errors
    ///
    /// [`Unsplit::Named`] where its outline makes no prism, or an open face of `a` may let what a
    /// foot adds into another opening; a spent budget or spent table, a stop and a defect as
    /// such; those of the offset that runs it on.
    fn wall(
        &self,
        (a, sides): (&Brep, &Sides),
        t: f64,
        work: &mut CapWork<'_>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Offset>, Unsplit> {
        let named = || {
            Unsplit::Named(ShellWhy::OpeningLost {
                face: self.face.id(),
            })
        };
        let Surface::Plane(plane) = self.face.surface() else {
            return Err(named());
        };
        let (frame, res) = (plane.frame(), self.res);
        let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
        let zone = Some(res.zone().mm());
        let mut loops =
            plane_loops_reading(self.face, frame.origin(), x, y, zone).ok_or_else(named)?;
        if loops.is_empty()
            || loops
                .iter()
                .map(Vec::len)
                .ne(self.feet.iter().map(Vec::len))
        {
            return Err(named());
        }
        let outer = loops.remove(0);
        let region = Region::new(outer, loops, res).map_err(|_| named())?;
        let mm = Length::from_mm;
        let span = if frame.z().as_vec().dot(self.normal) > 0.0 {
            Span::new(mm(-t), mm(0.0))
        } else {
            Span::new(mm(0.0), mm(t))
        };
        let prism = extrude(&region, frame, span, cx).map_err(|e| match (e.kind(), e) {
            (ErrorKind::Refused | ErrorKind::Unsupported, _) => named(),
            (ErrorKind::Cancelled, _) => OffsetError::Stopped.into(),
            (_, MakeError::Full(e)) => OffsetError::Defect(OffsetDefect::Table(e)).into(),
            (ErrorKind::Exhausted, _) => OffsetError::Exhausted.into(),
            (_, e) => OffsetError::Local(LocalError::from(LocalDefect::Make(e))).into(),
        })?;
        let feet: Vec<(FaceId, Foot)> = (prism.faces.walls.iter().flatten())
            .zip(self.feet.iter().flatten())
            .filter_map(|(&wall, foot)| foot.map(|foot| (wall, foot)))
            .collect();
        let asks: BTreeSet<FaceId> = feet.iter().map(|&(wall, _)| wall).collect();
        let asks: Vec<(FaceId, Length)> = asks.into_iter().map(|f| (f, mm(t))).collect();
        if asks.is_empty() {
            let changes = Changes::made(&prism.body);
            return Ok(Done::new(prism.body, changes, Report::empty(0)));
        }
        let made = offset_body_by(&prism.body, &asks, Join::Extend, cx)?;
        for (wall, foot) in feet {
            let moved = made.changes.faces.kept(wall);
            let part = self.added(&made.body, &moved, foot, work)?;
            if !sides.clear_of(a, &part.ok_or_else(named)?, res.zone().mm(), work)? {
                return Err(named());
            }
        }
        Ok(made)
    }

    /// What `foot` adds to the piece's wall `prism`: the hull of the edge and of
    /// the side `moved` from it, so with the corners where that side meets the next ones, and of
    /// the whole of a next side that is not flat. `None` where one of these can't be read.
    fn added(
        &self,
        prism: &Brep,
        moved: &[FaceId],
        foot: Foot,
        work: &mut CapWork<'_>,
    ) -> Result<Option<Reach>, OffsetError> {
        let ([at, end], m) = (foot.ends, foot.out);
        let mut along = vec![self.normal, m, self.normal.cross(m)];
        let moved: BTreeSet<FaceId> = moved.iter().copied().collect();
        let mut of = moved.clone();
        for f in moved.iter().filter_map(|&f| prism.face(f)) {
            for u in f.uses() {
                pay(work, 1)?;
                let beside = (u.edge().fins().map(|x| x.face)).filter(|x| !moved.contains(x));
                for next in beside.filter_map(|x| prism.face(x)) {
                    match outward_plane(next) {
                        Some((_, n)) => along.push(n),
                        None => {
                            of.insert(next.id());
                        }
                    }
                }
            }
        }
        if moved.is_empty() {
            return Ok(None);
        }
        let mut spans = Vec::new();
        for u in along {
            let far = (end - at).dot(u);
            let mut span = [far.min(0.0), far.max(0.0)];
            for &f in &of {
                let read = match prism.face(f) {
                    Some(f) => span_of(f, at, u, work)?,
                    None => None,
                };
                let Some([lo, hi]) = read else {
                    return Ok(None);
                };
                span = [span[0].min(lo), span[1].max(hi)];
            }
            spans.push((u, span));
        }
        Ok(Some(Reach { at, to: m, spans }))
    }
}

/// The caps of the lump `b` that stay where they are while its other faces move out by the wall
/// (module docs, **Caps**): each flat face that `made`, the changes of the filled body less the
/// body, took from the filled body and that no pocket wall leans past. The cap of an open face
/// stays only where it is a step, the lump running on past its plane, and no other face is open.
fn resting(
    b: &Brep,
    made: &Changes,
    opened: &BTreeSet<FaceId>,
    out: Length,
    cx: &Cx<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let zone = b.resolution().zone().mm();
    let from = |f: FaceId| made.faces.origins(f).into_iter().flat_map(|o| o.iter());
    let own = |f: FaceId| from(f).any(|o| matches!(o, Origin::Operand(..)));
    let open = |f: FaceId| {
        opened.contains(&f) || from(f).any(|o| matches!(o, Origin::Face(x) if opened.contains(x)))
    };
    let mut walls = Walls::new(b, own, open);
    let mut work = CapWork {
        budget: &mut cx.budget(),
        stop: cx.stop,
    };
    let mut stay = BTreeSet::new();
    for cap in b.faces().filter(|f| !own(f.id())) {
        let Some(plane) = outward_plane(cap) else {
            continue;
        };
        // An open face's cap: only a step's, the one open face there is.
        let past =
            |w: &Face<'_>| extent_from(*w, plane.0, plane.1).is_some_and(|(_, most)| most > zone);
        if open(cap.id())
            && (opened.len() > 1 || !b.faces().filter(|f| own(f.id())).any(|w| past(&w)))
        {
            continue;
        }
        if walls.let_stay(plane, out.mm(), &mut work)? {
            stay.insert(cap.id());
        }
    }
    Ok(stay)
}

/// A lump that could not be taken out of the pockets' material: a defect, as the lump is the
/// material's own.
fn parted(e: PartError) -> OffsetError {
    OffsetError::Defect(match e {
        PartError::Unfinished(u) => OffsetDefect::Finish(u.cause),
        PartError::TableFull(e) => OffsetDefect::Table(e),
        _ => OffsetDefect::Geometry,
    })
}

/// A cylinder face with its material outside, as far as it runs along its axis.
struct Bore {
    /// The face.
    face: FaceId,
    /// A point of the axis, and its direction.
    axis: (Point3, Vec3),
    /// The radius, millimetres.
    radius: f64,
    /// The face's reach along the axis from the point, low then high.
    span: (f64, f64),
}

impl Bore {
    /// `face` as a bore; `None` where it is no hollow round or has no box.
    fn of(face: Face<'_>) -> Option<Self> {
        let Surface::Cylinder(c) = face.surface() else {
            return None;
        };
        if !hollow_round(face) {
            return None;
        }
        // A cylinder's second parameter is the height along its axis, millimetres.
        let over = face.uv_box()?;
        Some(Self {
            face: face.id(),
            axis: (c.frame().origin(), c.frame().z().as_vec()),
            radius: c.radius().mm(),
            span: (over.min().y, over.max().y),
        })
    }

    /// The limits of the bore grown by `wall`, inside the inset of the body without its
    /// features: within the grown radius, and, for a bore ended by a single flat floor square
    /// to it, on the open side of the floor moved on by the wall. A bore that is a whole
    /// feature run through has no floor. `None` where the feature that holds the face is
    /// neither, or is not the only one that does.
    fn grown(&self, body: &Brep, found: &[Feature], wall: f64) -> Option<Vec<Limit>> {
        // In two features (one a flood that took this one in), neither is read as the bore: the
        // larger one's other faces are sides of the body without it.
        let mut holds = found.iter().filter(|f| f.faces.contains(&self.face));
        let (Some(f), None) = (holds.next(), holds.next()) else {
            return None;
        };
        let (at, along) = self.axis;
        let mut limits = vec![Limit::Round {
            at,
            along,
            radius: self.radius,
            out: wall,
        }];
        let mut rest = f.faces.iter().filter(|&&g| g != self.face);
        let Some(&floor) = rest.next() else {
            return f.through.then_some(limits);
        };
        // The floor's normal leaves the material, so it points out along the bore.
        let (at, n) = outward_plane(body.face(floor)?)?;
        if f.through || rest.next().is_some() || n.cross(along).length() > EFF_ZERO_RAD {
            return None;
        }
        limits.push(Limit::Flat {
            at,
            normal: -n,
            out: wall,
        });
        Some(limits)
    }
}

/// One side of a convex piece of space: a half space or a filled round, moved out by `out`
/// (in where it is negative), millimetres.
#[derive(Clone, Copy)]
enum Limit {
    /// The points behind the plane through `at` whose normal `normal` points out of the piece.
    Flat { at: Point3, normal: Vec3, out: f64 },
    /// The points within `radius` of the axis through `at` along `along`.
    Round {
        at: Point3,
        along: Vec3,
        radius: f64,
        out: f64,
    },
}

impl Limit {
    /// The body's side of `face`'s surface moved in by `wall`, for a plane and for a cylinder
    /// with its material inside; `None` for any other face.
    fn inset(face: Face<'_>, wall: f64) -> Option<Self> {
        match face.surface() {
            Surface::Plane(_) => {
                let (at, normal) = outward_plane(face)?;
                Some(Self::Flat {
                    at,
                    normal,
                    out: -wall,
                })
            }
            Surface::Cylinder(c) if !hollow_round(face) => Some(Self::Round {
                at: c.frame().origin(),
                along: c.frame().z().as_vec(),
                radius: c.radius().mm(),
                out: -wall,
            }),
            _ => None,
        }
    }

    /// A lower bound on how far inside the limit `p` lies, negative outside. Every step is
    /// rounded outward, so a body placed far out, where the rounding of its coordinates is no
    /// longer small beside a margin, loses the margin here and not in the answer.
    fn slack(&self, p: Point3) -> f64 {
        let from = |at: Point3| p.map(Ivl::from) - at.map(Ivl::from);
        let size = |v: Vec3<Ivl>| (v.x.square() + v.y.square() + v.z.square()).sqrt();
        let left = match *self {
            Self::Flat { at, normal, out } => {
                let n = normal.map(Ivl::from);
                Ivl::from(out) - from(at).dot(n) / size(n)
            }
            Self::Round {
                at,
                along,
                radius,
                out,
            } => {
                let u = along.map(Ivl::from);
                Ivl::from(radius) + Ivl::from(out) - size(from(at).cross(u)) / size(u)
            }
        };
        left.lo
    }

    /// `p` moved by `by` square to the limit, inward; `None` on a round's axis, where no
    /// way leads further in.
    fn inward(&self, p: Point3, by: f64) -> Option<Point3> {
        match *self {
            Self::Flat { normal, .. } => Some(p - normal * by),
            Self::Round { at, along, .. } => {
                let d = p - at;
                let d = d - along * d.dot(along);
                let far = d.length();
                (far > by).then(|| p - d * (by / far))
            }
        }
    }
}

/// How many moves [`witness`] makes before it gives up: a bound on the search alone, as a
/// point not found leaves the overlap unproved.
const WITNESS_MOVES: u32 = 64;

/// A point more than `margin` inside each of `limits`, sought from `p`: the limit it is least
/// inside moves it in until it is two margins inside that one. The limits are convex, so such
/// moves near a point inside them all where there is one. The point returned is proved
/// ([`Limit::slack`]); `None` proves nothing.
fn witness(limits: &[Limit], mut p: Point3, margin: f64) -> Option<Point3> {
    for _ in 0..WITNESS_MOVES {
        let (least, slack) = limits
            .iter()
            .map(|l| (l, l.slack(p)))
            .min_by(|a, b| a.1.total_cmp(&b.1))?;
        if slack > margin {
            return Some(p);
        }
        p = least.inward(p, 2.0 * margin - slack)?;
    }
    None
}

/// Whether two plain bores of `body`, no face of them open, are proved to overlap once grown
/// by the inward wall `t < 0`, inside the inset of the body without its bores (module docs,
/// **Bores that meet**). `false` where it is not proved.
///
/// The body without its plain bores is `A`. It is one ordinary closed filled solid, every other
/// face of the body is a plane or a cylinder with its material inside, and every edge between
/// two of them is convex ([`convex_without`]), so `A` is the intersection of their sides. A
/// bore's material is `A` cut by its cylinder, down to its floor, and grown by the wall it is,
/// inside `A`'s inset, all within the grown radius on the open side of the moved floor
/// ([`Bore::grown`]). The proof is one point inside the inset, both grown radii and both moved
/// floors, each by its own margin of a zone ([`witness`]). The nearest points of the two axes
/// only say where the search for it starts.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] from the convexity reads.
pub(crate) fn bores_meet(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    // The pairs near enough, from the faces alone, before any edge's convexity is read: most
    // bodies stop here.
    if t >= 0.0 {
        return Ok(false);
    }
    let wall = -t;
    let zone = body.resolution().zone().mm();
    let bores: Vec<Bore> = body
        .faces()
        .filter(|f| !opened.contains(&f.id()))
        .filter_map(Bore::of)
        .collect();
    let mut near = bores
        .iter()
        .enumerate()
        .flat_map(|(i, a)| bores.iter().skip(i + 1).map(move |b| (a, b)))
        .filter_map(|(a, b)| {
            let (p, q) = nearest(a, b, wall)?;
            let (ra, rb) = (a.radius + wall, b.radius + wall);
            // The point that shares the gap out as the grown radii do.
            ((q - p).length() < ra + rb).then(|| (a, b, p + (q - p) * (ra / (ra + rb))))
        })
        .peekable();
    if near.peek().is_none() {
        return Ok(false);
    }
    let Some(found) = pockets(body, cx) else {
        return Ok(false);
    };
    if cx.stop.is_set() {
        return Err(OffsetError::Stopped);
    }
    // Each plain bore's limits, and the faces of them all: any other feature's faces are read
    // as sides of `A`, so a boss or a pocket of another kind leaves it unproved.
    let plain: BTreeMap<FaceId, Vec<Limit>> = bores
        .iter()
        .filter_map(|b| Some((b.face, b.grown(body, &found, wall)?)))
        .collect();
    let of_bores: BTreeSet<FaceId> = found
        .iter()
        .filter(|f| f.faces.iter().any(|g| plain.contains_key(g)))
        .flat_map(|f| f.faces.iter().copied())
        .collect();
    if of_bores.iter().any(|f| opened.contains(f)) {
        return Ok(false);
    }
    let Some(inset) = body
        .faces()
        .filter(|f| !of_bores.contains(&f.id()))
        .map(|f| Limit::inset(f, wall))
        .collect::<Option<Vec<Limit>>>()
    else {
        return Ok(false);
    };
    let overlap = near.any(|(a, b, start)| {
        let (Some(of_a), Some(of_b)) = (plain.get(&a.face), plain.get(&b.face)) else {
            return false;
        };
        let limits = [inset.as_slice(), of_a, of_b].concat();
        witness(&limits, start, zone).is_some()
    });
    if !overlap {
        return Ok(false);
    }
    convex_without(body, &of_bores, &mut cx.budget(), cx.stop)
}

/// Points tried across a face each way by [`breaks_out`], and the halvings of their spacing that
/// follow the nearest one down.
const ACROSS: u8 = 8;
const HALVINGS: usize = 24;

/// Whether a plain bore of `body`, no face of its feature open, is shown to break out through another
/// face once both are moved by the inward wall `t < 0` (module docs, **Bores that break out**): a point
/// of a face outside the feature, sunk by the wall, stands in the bore's grown material by more than
/// a zone. That material is read only for a bore that is a whole feature run through, or one
/// ended by a single flat floor square to it, within the floor moved on ([`Bore::grown`]); a bore with
/// a pin standing in it, or in two features, shows nothing (1290H). The faces the bore opens
/// through are left out: its rim passes their sunk planes in any offset.
///
/// The point is within the wall of the face, so it is not inside the inset of the body without the
/// bore, and the grown bore holds it: the bore leaves that inset. `false` says only that no such
/// point was found; the offset face by face is asked then, and its gate refuses such a body.
///
/// perf: 64 points of each face for each bore, and a descent from the nearest, on every cavity
/// source with rounds taken off; the features read once, and only where a point is found.
///
/// # Errors
///
/// [`OffsetError::Stopped`].
pub(crate) fn breaks_out(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    if t >= 0.0 {
        return Ok(false);
    }
    let (wall, zone) = (-t, body.resolution().zone().mm());
    let mut found: Option<Vec<Feature>> = None;
    for bore in body.faces().filter(|f| !opened.contains(&f.id())) {
        let Some(b) = Bore::of(bore) else {
            continue;
        };
        let beside: BTreeSet<FaceId> = bore
            .uses()
            .flat_map(|u| u.edge().fins().map(|n| n.face))
            .chain([b.face])
            .collect();
        for face in body
            .faces()
            .filter(|f| !opened.contains(&f.id()) && !beside.contains(&f.id()))
        {
            if cx.stop.is_set() {
                return Err(OffsetError::Stopped);
            }
            let Some(p) = sunk_within(body, face, &b, wall, b.radius + wall - zone) else {
                continue;
            };
            if found.is_none() {
                let read = pockets(body, cx);
                if cx.stop.is_set() {
                    return Err(OffsetError::Stopped);
                }
                found = Some(read.unwrap_or_default());
            }
            let features = found.as_deref().unwrap_or_default();
            // the one feature that holds the bore, as `grown` asks
            let Some(limits) = b.grown(body, features, wall) else {
                break;
            };
            let own = |g: &FaceId| {
                let mut of = features.iter().filter(|f| f.faces.contains(&b.face));
                of.any(|f| f.faces.contains(g))
            };
            if body
                .faces()
                .any(|g| opened.contains(&g.id()) && own(&g.id()))
            {
                break;
            }
            if !own(&face.id()) && limits.iter().all(|l| l.slack(p) > zone) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// A point of `face` sunk by `wall`, found within `reach` of the axis of `bore` and between its ends
/// ([`breaks_out`]); `None` where none is found.
fn sunk_within(body: &Brep, face: Face<'_>, bore: &Bore, wall: f64, reach: f64) -> Option<Point3> {
    let read = scx_bodyq::trimmed_face(body, face.id()).ok()?;
    let over = read.uv_bounds();
    let (lo, size) = (over.min(), over.size());
    let (at, along) = bore.axis;
    // How far from the axis the face's sunk point at `uv` stands; none past the bore's ends.
    let off = |uv: Point2| {
        let s = read.sample(uv).ok()?;
        let p = s.point - s.normal?.as_vec() * wall;
        let h = (p - at).dot(along);
        (h > bore.span.0 && h < bore.span.1).then(|| ((p - at - along * h).length(), p))
    };
    let inside = |uv: Point2| face.contains_uv(uv) == Some(UvSide::Inside);
    let step = |i: u8| (f64::from(i) + 0.5) / f64::from(ACROSS);
    let ((mut d, mut p), mut uv) = (0..ACROSS)
        .flat_map(|i| (0..ACROSS).map(move |j| (i, j)))
        .map(|(i, j)| Point2::new(lo.x + size.x * step(i), lo.y + size.y * step(j)))
        .filter(|&uv| inside(uv))
        .filter_map(|uv| Some((off(uv)?, uv)))
        .min_by(|a, b| a.0.0.total_cmp(&b.0.0))?;
    let mut h = 0.5 / f64::from(ACROSS);
    for _ in 0..HALVINGS {
        if d < reach {
            return Some(p);
        }
        for (x, y) in [(h, 0.0), (-h, 0.0), (0.0, h), (0.0, -h)] {
            let to = Point2::new(uv.x + size.x * x, uv.y + size.y * y);
            if let Some(e) = off(to).filter(|e| e.0 < d && inside(to)) {
                ((d, p), uv) = (e, to);
            }
        }
        h *= 0.5;
    }
    (d < reach).then_some(p)
}

/// Whether `body` without the pockets of faces `gone` is proved to be the intersection of its
/// other faces' sides, each of which is convex.
///
/// A closed connected surface that is convex about each of its points bounds a convex solid.
/// So the body is one filled solid with nothing else in it, two uses on every edge; every edge
/// between two faces left is convex; and those edges join all the faces left, which is that the
/// boundary left is one piece (a bore that runs on into a hollow would leave two).
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] from the convexity reads.
pub(crate) fn convex_without(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, OffsetError> {
    // The outside and the solid, a shell each.
    let ordinary = body.regions().len() == 2
        && body.lumps().count() == 1
        && body.shells().len() == 2
        && body
            .shells()
            .all(|s| s.wires().len() == 0 && s.lone_vertices().len() == 0);
    if !ordinary {
        return Ok(false);
    }
    let mut beside: BTreeMap<FaceId, Vec<FaceId>> = body
        .faces()
        .map(|f| (f.id(), Vec::new()))
        .filter(|(f, _)| !gone.contains(f))
        .collect();
    for edge in body.edges() {
        // on the edges passed over too, which charge nothing
        stop.check().map_err(|_| OffsetError::Stopped)?;
        if matches!(edge.shape(), EdgeShape::Collapsed) {
            continue;
        }
        let on: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let &[f, g] = on.as_slice() else {
            return Ok(false);
        };
        if f == g || gone.contains(&f) || gone.contains(&g) {
            continue;
        }
        match convex_along(body, edge.id(), EFF_ZERO_RAD, budget, stop) {
            Ok(ConvexAlong::Convex) => {}
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Ok(_) | Err(_) => return Ok(false),
        }
        beside.entry(f).or_default().push(g);
        beside.entry(g).or_default().push(f);
    }
    let mut reached = BTreeSet::new();
    let mut next: Vec<FaceId> = beside.keys().take(1).copied().collect();
    while let Some(f) = next.pop() {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        if reached.insert(f) {
            next.extend(beside.get(&f).into_iter().flatten());
        }
    }
    Ok(!reached.is_empty() && reached.len() == beside.len())
}

/// The points of `a`'s and `b`'s axes nearest each other, each axis cut to its face's reach
/// and the wall `more` past it, where a moved floor stands; `None` for parallel axes (a
/// prism's bores, which its section takes: `crate::regions`).
fn nearest(a: &Bore, b: &Bore, more: f64) -> Option<(Point3, Point3)> {
    let ((o, u), (c, v)) = (a.axis, b.axis);
    let (w, k) = (c - o, u.dot(v));
    let det = u.cross(v).length_squared();
    if det <= EFF_ZERO_RAD * EFF_ZERO_RAD {
        return None;
    }
    let cut = |x: f64, (lo, hi): (f64, f64)| x.max(lo - more).min(hi + more);
    // The free pair, then each axis cut to its reach and the other read again from it.
    let s = cut((w.dot(u) - k * w.dot(v)) / det, a.span);
    let r = cut(s * k - w.dot(v), b.span);
    let s = cut(r * k + w.dot(u), a.span);
    Some((o + u * s, c + v * r))
}

/// The shell's refusal `why`, as a step's.
fn refused(why: ShellWhy) -> Unsplit {
    Unsplit::Step(OffsetError::Unsupported(OffsetUnsupported::Shell(why)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::f64::consts::PI;

    use scx_boolean::{BooleanError, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, PlainCx, Proofs, Scratch, Settings};
    use scx_mass::{RelAccuracy, volume};
    use scx_num::budget::Stop;
    use scx_num::fmath;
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

    /// The block [0, 40]^3 less a bore for each of `bores`, in their order: from a point along
    /// a direction, its radius and depth.
    fn drilled(bores: &[([f64; 3], Vec3, f64, f64)], cx: &mut Cx<'_>) -> Brep {
        let blk = scx_make::block(&Frame::WORLD, [40.0; 3].map(mm), cx)
            .unwrap()
            .body;
        bores.iter().fold(blk, |body, &(from, along, r, deep)| {
            // Square to the direction, which is along an axis.
            let x = Vec3::new(along.y.abs(), along.z.abs(), along.x.abs());
            let at = Frame::new(from.into(), along, x).unwrap();
            let tool = scx_make::cylinder(&at, mm(r), mm(deep), cx).unwrap().body;
            boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body
        })
    }

    /// A bore of radius 2 along x to a flat floor at the block's middle, x = 20, and one of
    /// radius 2 through it along z, `off` past that floor.
    fn floored_beside_through(off: f64, cx: &mut Cx<'_>) -> Brep {
        drilled(
            &[
                ([0.0, 20.0, 20.0], Vec3::X, 2.0, 20.0),
                ([20.0 + off, 20.0, 0.0], Vec3::Z, 2.0, 40.0),
            ],
            cx,
        )
    }

    /// The area common to discs of radii `r` and `s`, their middles `c` apart.
    fn lens(r: f64, s: f64, c: f64) -> f64 {
        if r <= 0.0 || s <= 0.0 || c >= r + s {
            return 0.0;
        }
        if c <= (r - s).abs() {
            let least = r.min(s);
            return PI * least * least;
        }
        let x = (c * c + r * r - s * s) / (2.0 * c);
        let cap = |r: f64, x: f64| r * r * fmath::acos(x / r) - x * (r * r - x * x).sqrt();
        cap(r, x) + cap(s, c - x)
    }

    /// Row PF10155: a round pocket that widens downwards at 45 degrees, its rim 0.1 from the foot
    /// of a boss that leans back at 60. Beyond the rim the boss's inset stands above the block's
    /// top less than the wall from the pocket's wall, so the pocket's cap there has to move with
    /// the wall. By hand, from the discs of each height; were the cap to stay, the cavity would
    /// be `thin` larger.
    #[test]
    fn a_cap_a_wall_leans_past_moves_with_it() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let slope = PI / 3.0;
        let (foot, high) = (6.0, 6.0);
        let apart = 4.0 + 0.1 + foot;
        let at = |x: f64, z: f64| Frame::new(Point3::new(x, 30.0, z), Vec3::Z, Vec3::X).unwrap();
        let blk = scx_make::block(&Frame::WORLD, [60.0, 60.0, 20.0].map(mm), cx)
            .unwrap()
            .body;
        let radii = [foot, foot - high / fmath::tan(slope)].map(mm);
        let boss = scx_make::cone(&at(20.0 + apart, 20.0), radii, mm(high), cx)
            .unwrap()
            .body;
        let tool = scx_make::cone(&at(20.0, 12.0), [12.0, 4.0].map(mm), mm(8.0), cx)
            .unwrap()
            .body;
        let body = boolean(&blk, &boss, BooleanOp::Union, cx).unwrap().body;
        let body = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body;
        for t in [1.0, 1.5, 2.0] {
            let pocket = |z: f64| 24.0 - z + 2f64.sqrt() * t;
            let n = 200_000;
            let sum = |from: f64, to: f64, f: &dyn Fn(f64) -> f64| -> f64 {
                let h = (to - from) / f64::from(n);
                (0..n).map(|i| h * f(from + h * (f64::from(i) + 0.5))).sum()
            };
            let boss = |z: f64| foot - t / fmath::sin(slope) - (z - 20.0) / fmath::tan(slope);
            let side = 60.0 - 2.0 * t;
            let want = side * side * (20.0 - 2.0 * t)
                - sum(12.0 - t, 20.0 - t, &|z| PI * pocket(z) * pocket(z))
                + sum(20.0 - t, 26.0 - t, &|z| {
                    PI * boss(z) * boss(z) - lens(boss(z), pocket(z), apart)
                });
            let thin = sum(20.0, 26.0 - t, &|z| lens(boss(z), pocket(z), apart));
            let made = cavity(&body, &BTreeSet::new(), mm(-t), Join::Extend, cx)
                .unwrap()
                .unwrap();
            let got = volume(
                &made.body,
                RelAccuracy::new(1e-12).unwrap(),
                cx.scratch,
                &mut Budget::unlimited(),
                cx.stop,
            )
            .unwrap()
            .value;
            assert!(thin > 5e-3, "wall {t}: {thin}");
            assert!(
                (got - want).abs() < 1e-5,
                "wall {t}: {got}, by hand {want}, thin {thin}"
            );
        }
    }

    /// A block whose top slopes, z = h = `fall` (x + 0.05 y - 0.1), but for a level roof z = 0 cut
    /// into it from y 1.6 on, and a square notch across both, `-4 <= x <= 0`, all lengths times
    /// `long`; the slope is open. Under the slope the cavity stands past the roof's plane beside
    /// the notch, up to y `1.6 - t`. Were the notch's level cap to stay, it would come `short` too
    /// near the notch there. By hand, from the heights over the plane. The split is asked, and
    /// the whole shell: at the full slope another route builds that one, over the long notch at
    /// 1e-6 and 1.5e-6 the split does.
    #[test]
    fn a_level_cap_beside_a_sloping_opening_moves_with_the_walls() {
        sloping_opening(1.0, 1.0, 1e-5);
        for fall in [1e-6, 1.5e-6, 2e-6, 1e-5] {
            // One step of a double at the cavity's 4e14 mm3 is 0.0625.
            sloping_opening(1000.0, fall, 0.5);
        }
    }

    fn sloping_opening(long: f64, fall: f64, near: f64) {
        // The integral of the positive part of `h + c` over a box.
        let above = |c: f64, [x0, x1]: [f64; 2], [y0, y1]: [f64; 2]| {
            let h = |x: f64, y: f64| x + 0.05 * y - 0.1 * long + c / fall;
            if h(x0, y0) >= 0.0 {
                return fall * h(0.5 * (x0 + x1), 0.5 * (y0 + y1)) * (x1 - x0) * (y1 - y0);
            }
            let cube = |x: f64, y: f64| {
                let h = h(x, y).max(0.0);
                h * h * h
            };
            fall * (cube(x1, y1) - cube(x0, y1) - cube(x1, y0) + cube(x0, y0)) / 0.3
        };
        let slope = |x: f64, y: f64| fall * (x + 0.05 * y - 0.1 * long);
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let block = |at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
            let at = at.map(|a| a * long);
            let frame = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
            let size = size.map(|a| mm(a * long));
            scx_make::block(&frame, size, cx).unwrap().body
        };
        let corners: Vec<Point3> = [0.0, 120.0]
            .iter()
            .flat_map(|&up| {
                [(-40.0, -90.0), (40.0, -90.0), (40.0, 90.0), (-40.0, 90.0)].map(|(x, y)| {
                    let (x, y) = (x * long, y * long);
                    Point3::new(x, y, slope(x, y) + up * long)
                })
            })
            .collect();
        let rings = [
            [3, 2, 1, 0],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [1, 2, 6, 5],
            [2, 3, 7, 6],
            [3, 0, 4, 7],
        ];
        let over = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
        let mut body = block([-30.0, -80.0, -50.0], [60.0, 160.0, 90.0], cx);
        let roof = block([-31.0, 1.6, 0.0], [62.0, 90.0, 60.0], cx);
        let notch = block([-4.0, -60.0, -12.0], [4.0, 120.0, 60.0], cx);
        for tool in [over, roof, notch] {
            body = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body;
        }
        let tilted =
            |(_, n): (Point3, Vec3)| n.dot(Vec3::Z) > 0.5 && n.x < -0.5 * fall && n.y < 0.0;
        let opened: BTreeSet<FaceId> = (body.faces())
            .filter(|&f| outward_plane(f).is_some_and(tilted))
            .map(Face::id)
            .collect();
        assert_eq!(opened.len(), 1);
        for t in [0.5, 1.0, 1.4].map(|t| t * long) {
            let [x30, y80, x4, y60, deep, step] =
                [30.0, 80.0, 4.0, 60.0, 12.0, 1.6].map(|a| a * long);
            let area = |x: [f64; 2], y: [f64; 2]| (x[1] - x[0]) * (y[1] - y[0]);
            // The heights over z = 0, summed over a box: the slope's, and from `1.6 - t` on no
            // more than the wall under the roof.
            let high = |x: [f64; 2], y: [f64; 2]| {
                area(x, y) * slope(0.5 * (x[0] + x[1]), 0.5 * (y[0] + y[1]))
                    - above(t, x, [step - t, y[1]])
            };
            let (x, y) = ([t - x30, x30 - t], [t - y80, y80 - t]);
            let (nx, ny) = ([-x4 - t, t], [-y60 - t, y60 + t]);
            let want = high(x, y) + area(x, y) * (50.0 * long - t)
                - high(nx, ny)
                - area(nx, ny) * (deep + t);
            let short = above(0.0, nx, [-y60 - t, step - t]);
            assert!(short > 600.0 * near, "slope {fall}, wall {t}: {short}");
            let made = cavity(&body, &opened, mm(-t), Join::Extend, cx)
                .unwrap()
                .unwrap();
            let mut got = vec![("split", sized(&made.body))];
            let faces: Vec<FaceId> = opened.iter().copied().collect();
            for (name, proofs) in [("prove", Proofs::Prove), ("sample", Proofs::Sample)] {
                let (settings, stop) = (Settings::new().with_proofs(proofs), Stop::new());
                let mut scratch = Scratch::new();
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = crate::shell(&body, &faces, mm(-t), Join::Extend, cx).unwrap();
                got.push((name, sized(&body) - sized(&made.body)));
            }
            for (name, got) in got {
                assert!(
                    (got - want).abs() < near,
                    "{name}, slope {fall}, wall {t}: {got}, by hand {want}, short {short}"
                );
            }
        }
    }

    /// Row PF10193: a slot through a block's top runs on into the pad beside it, a step on the one
    /// open face. With a square end the top's cap stays. Where the slot's sides lean by 1e-6, less
    /// than a wall may, and meet in a tip of 1e-5, the edge there leans past the top by a tenth,
    /// and the cap moves. It moves as well where the pad's side is open too.
    #[test]
    fn an_open_step_stays_unless_its_walls_join_in_an_edge_that_leans() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let at = |x: f64, z: f64| Frame::new(Point3::new(x, -15.0, z), Vec3::Z, Vec3::X).unwrap();
        let blk = scx_make::block(&at(-2010.0, -20.0), [2030.0, 30.0, 20.0].map(mm), cx).unwrap();
        let pad = scx_make::block(&at(-1000.0, 0.0), [1020.0, 30.0, 10.0].map(mm), cx).unwrap();
        let whole = boolean(&blk.body, &pad.body, BooleanOp::Union, cx)
            .unwrap()
            .body;
        let on = |f: Face<'_>, x: f64, z: f64| {
            outward_plane(f).is_some_and(|(p, n)| {
                n.dot(Vec3::new(-x, 0.0, z)) > 0.999
                    && (p - Point3::new(-1000.0, 0.0, 0.0)).dot(n).abs() < 1e-9
            })
        };
        let named = |x: f64, z: f64| whole.faces().find(|f| on(*f, x, z)).unwrap().id();
        let (top, side) = (named(0.0, 1.0), named(1.0, 0.0));
        for (acute, only, want) in [
            (false, true, true),
            (true, true, false),
            (false, false, false),
        ] {
            let ring = |z: f64| -> Vec<Point3> {
                let tip = -0.1 * z;
                let xy = if acute {
                    let y = (2000.0 + tip) / 1e5;
                    vec![(tip, 0.0), (-2000.0, y), (-2000.0, -y)]
                } else {
                    vec![(0.0, -5.0), (0.0, 5.0), (-2000.0, 5.0), (-2000.0, -5.0)]
                };
                xy.into_iter().map(|(x, y)| Point3::new(x, y, z)).collect()
            };
            let (high, low) = (ring(5.0), ring(-10.0));
            let n = high.len();
            let corners: Vec<Point3> = high.into_iter().chain(low).collect();
            let mut rings: Vec<Vec<usize>> = vec![(0..n).collect(), (n..2 * n).rev().collect()];
            rings.extend((0..n).map(|i| vec![n + i, n + (i + 1) % n, (i + 1) % n, i]));
            let tool = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
            let body = solid_boolean(&whole, &tool, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
            let lump = solid_boolean(&whole, &body, BooleanOp::Subtract, cx).unwrap();
            let opened: BTreeSet<FaceId> = if only {
                [top].into()
            } else {
                [top, side].into()
            };
            let stay = resting(&lump.body, &lump.changes, &opened, mm(1.0), cx).unwrap();
            let got = (lump.body.faces()).any(|f| on(f, 0.0, 1.0) && stay.contains(&f.id()));
            assert_eq!(got, want, "acute {acute}, only the top open {only}");
        }
    }

    /// A step on a sloping opening: the open top is z = h = `fall` (x + 0.05 y) - 0.1 up to y 1.6,
    /// where the block rises to a closed top at z = 60, and a square notch, `-4 long <= x <= 0`,
    /// runs through both. Its far side leans past the opening by `fall`: past the angle a wall may
    /// lean, the step's cap moves, and below it stays. Either way by hand, a sum of heights.
    #[test]
    fn a_step_on_a_sloping_opening_keeps_its_wall() {
        for (long, fall, near) in [
            (1.0, 1.0, 1e-5),
            (1000.0, 1e-6, 1e-3),
            (1000.0, 3e-6, 1e-3),
            (1000.0, 1e-5, 1e-3),
        ] {
            let slope = |x: f64, y: f64| fall * (x + 0.05 * y) - 0.1;
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let cx = &mut plain.cx(&doc);
            let block = |at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
                let at = Point3::new(at[0] * long, at[1], at[2]);
                let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
                let size = [size[0] * long, size[1], size[2]].map(mm);
                scx_make::block(&frame, size, cx).unwrap().body
            };
            let corners: Vec<Point3> = [0.0, 120.0]
                .iter()
                .flat_map(|&up| {
                    [(-40.0, -90.0), (40.0, -90.0), (40.0, 1.6), (-40.0, 1.6)]
                        .map(|(x, y)| Point3::new(x * long, y, slope(x * long, y) + up))
                })
                .collect();
            let rings = [
                [3, 2, 1, 0],
                [4, 5, 6, 7],
                [0, 1, 5, 4],
                [1, 2, 6, 5],
                [2, 3, 7, 6],
                [3, 0, 4, 7],
            ];
            let over = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
            let mut body = block([-30.0, -80.0, -50.0], [60.0, 160.0, 110.0], cx);
            let notch = block([-4.0, -60.0, -12.0], [4.0, 120.0, 80.0], cx);
            for tool in [over, notch] {
                body = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body;
            }
            // The one face that looks up and leans back.
            let opened: BTreeSet<FaceId> = (body.faces())
                .filter(|&f| outward_plane(f).is_some_and(|(_, n)| n.z > 0.5 && n.x < -0.5 * fall))
                .map(Face::id)
                .collect();
            assert_eq!(opened.len(), 1);
            for t in [0.5, 1.0, 1.4] {
                // What lies over z = `low` in a box: up to the slope, and past the moved step up
                // to the moved top.
                let over = |[x0, x1]: [f64; 2], [y0, y1]: [f64; 2], low: f64| {
                    let step = 1.6 + t;
                    let sloped = slope(0.5 * (x0 + x1), 0.5 * (y0 + step)) - low;
                    (x1 - x0) * ((step - y0) * sloped + (y1 - step) * (60.0 - t - low))
                };
                let ends = [t - 30.0 * long, 30.0 * long - t];
                let want = over(ends, [t - 80.0, 80.0 - t], t - 50.0)
                    - over([-4.0 * long - t, t], [-60.0 - t, 60.0 + t], -12.0 - t);
                let split = cavity(&body, &opened, mm(-t), Join::Extend, cx)
                    .unwrap()
                    .unwrap();
                let mut got = vec![("split", sized(&split.body))];
                let faces: Vec<FaceId> = opened.iter().copied().collect();
                for (name, proofs) in [("prove", Proofs::Prove), ("sample", Proofs::Sample)] {
                    let (settings, stop) = (Settings::new().with_proofs(proofs), Stop::new());
                    let mut scratch = Scratch::new();
                    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let made = crate::shell(&body, &faces, mm(-t), Join::Extend, cx).unwrap();
                    got.push((name, sized(&body) - sized(&made.body)));
                }
                for (name, got) in got {
                    assert!(
                        (got - want).abs() < near,
                        "{name}, slope {fall}, wall {t}: {got}, by hand {want}"
                    );
                }
            }
        }
    }

    /// Row PF10232: two slots cut a pad's side into three pieces, the middle one open. Both closed
    /// ones are read on one budget: what they need together is enough, one unit less is not, and
    /// neither that nor a stop is a refusal of the piece.
    #[test]
    fn the_closed_pieces_of_a_side_are_read_on_one_budget() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let block = |at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
            let frame = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&frame, size.map(mm), cx).unwrap().body
        };
        let mut body = block([0.0; 3], [50.0, 40.0, 20.0], cx);
        let pad = block([19.0, 22.0, 20.0], [12.0, 4.0, 3.0], cx);
        body = boolean(&body, &pad, BooleanOp::Union, cx).unwrap().body;
        for x in [21.0, 27.0] {
            let slot = block([x, 15.0, 12.0], [2.0, 8.0, 30.0], cx);
            body = boolean(&body, &slot, BooleanOp::Subtract, cx).unwrap().body;
        }
        let middle = (body.faces())
            .find(|&f| {
                let ends = |u: Vec3| extent_from(f, Point3::ORIGIN, u).unwrap();
                outward_plane(f).is_some_and(|(_, n)| n.y < -0.9)
                    && ends(Vec3::Z).0 > 19.9
                    && ends(Vec3::X).0 > 22.9
                    && ends(Vec3::X).1 < 27.1
            })
            .unwrap();
        let opened: BTreeSet<FaceId> = [middle.id()].into();
        let faces: Vec<FaceId> = (pockets(&body, cx).unwrap().into_iter())
            .filter(|f| scx_local::delete_picks_alone(&body, &f.faces, cx).is_ok())
            .flat_map(|f| f.faces)
            .collect();
        let filled = scx_local::delete_picks_alone(&body, &faces, cx).unwrap();
        let gone: BTreeSet<FaceId> = faces.into_iter().collect();
        let sides = Sides::of(&body, &filled.changes, &opened, &gone)
            .ok()
            .unwrap();
        assert_eq!(sides.closed.len(), 2);
        let mut read = |limit: u64, stop: &Stop| {
            let budget = &mut Budget::new(limit);
            let work = &mut CapWork { budget, stop };
            let a = &filled.body;
            let made = (sides.pieces(&body, &opened, &gone, a, 1.0, work)).and_then(|pieces| {
                let walls = (pieces.iter()).map(|p| p.wall((a, &sides), 1.0, work, cx));
                walls.collect::<Result<Vec<_>, _>>()
            });
            (made.map(|p| p.len()), work.budget.used())
        };
        let go = Stop::new();
        let (all, used) = read(u64::MAX, &go);
        assert!(matches!(all, Ok(2)));
        assert_eq!(used % 2, 0, "each piece costs the same");
        assert!(matches!(read(used, &go).0, Ok(2)));
        for limit in [0, used / 2, used - 1] {
            let short = read(limit, &go).0;
            assert!(matches!(short, Err(Unsplit::Step(OffsetError::Exhausted))));
        }
        let stop = Stop::new();
        stop.set();
        let stopped = read(u64::MAX, &stop).0;
        assert!(matches!(stopped, Err(Unsplit::Step(OffsetError::Stopped))));
    }

    /// An open face that looks away from a part's way costs a unit and a look at the stop too: a
    /// block's bottom, for a way up.
    #[test]
    fn an_open_face_that_looks_away_is_paid_for() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let body = (scx_make::block(&frame, [4.0, 3.0, 2.0].map(mm), cx).unwrap()).body;
        let bottom = (body.faces())
            .find(|&f| outward_plane(f).is_some_and(|(_, n)| n.z < -0.9))
            .unwrap();
        let sides = Sides {
            open: [bottom.id()].into(),
            closed: Vec::new(),
        };
        let part = Reach {
            at: Point3::ORIGIN,
            to: Vec3::Z,
            spans: vec![(Vec3::X, [1.0, 2.0])],
        };
        let zone = body.resolution().zone().mm();
        let read = |limit: u64, stop: &Stop| {
            let budget = &mut Budget::new(limit);
            let made = sides.clear_of(&body, &part, zone, &mut CapWork { budget, stop });
            (made, budget.used())
        };
        let (go, stop) = (Stop::new(), Stop::new());
        stop.set();
        assert!(matches!(read(1, &go), (Ok(true), 1)));
        assert!(matches!(read(0, &go).0, Err(OffsetError::Exhausted)));
        assert!(matches!(read(1, &stop).0, Err(OffsetError::Stopped)));
    }

    /// Row PF10232: past the end of a foot the wall has a corner, to a leaning end's plane or to the
    /// wall of a second foot beside the first. An opening that looks up in it is found, one a
    /// zone into it stands at its side, and one below the wall is outside.
    #[test]
    fn an_opening_in_the_corner_a_foot_adds_is_found() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let block = |at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
            let frame = Frame::new(at.into(), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&frame, size.map(mm), cx).unwrap().body
        };
        let slope = 10f64.sqrt();
        for leans in [true, false] {
            let base = block([0.0; 3], [50.0, 40.0, 20.0], cx);
            let pad = block([20.0, 22.0, 20.0], [11.0, 6.0, 3.0], cx);
            let mut body = boolean(&base, &pad, BooleanOp::Union, cx).unwrap().body;
            // An end that leans back by one in three, or a boss across it.
            if leans {
                let out = Vec3::new(3.0 / slope, 0.0, 1.0 / slope);
                let frame = Frame::new([31.0, 10.0, 20.0].into(), out, Vec3::Y).unwrap();
                let end = scx_make::block(&frame, [30.0, 9.0, 9.0].map(mm), cx).unwrap();
                body = (boolean(&body, &end.body, BooleanOp::Subtract, cx).unwrap()).body;
            } else {
                let boss = block([31.0, 17.0, 20.0], [6.0, 13.0, 6.0], cx);
                body = boolean(&body, &boss, BooleanOp::Union, cx).unwrap().body;
            }
            let slot = block([24.0, 15.0, 12.0], [2.0, 9.0, 30.0], cx);
            body = boolean(&body, &slot, BooleanOp::Subtract, cx).unwrap().body;
            let side = |right: bool| {
                (body.faces())
                    .find(|&f| {
                        let ends = |u: Vec3| extent_from(f, Point3::ORIGIN, u).unwrap();
                        outward_plane(f).is_some_and(|(at, n)| n.y < -0.9 && at.y == 22.0)
                            && (ends(Vec3::X).0 > 25.0) == right
                    })
                    .unwrap()
                    .id()
            };
            let (opened, none) = ([side(false)].into(), BTreeSet::new());
            let sides = |open: BTreeSet<FaceId>| Sides {
                open,
                closed: vec![side(true)],
            };
            let budget = &mut Budget::unlimited();
            let work = &mut CapWork {
                budget,
                stop: &Stop::new(),
            };
            let pieces = sides(none.clone()).pieces(&body, &opened, &none, &body, 1.0, work);
            let piece = pieces.ok().unwrap().remove(0);
            let zone = body.resolution().zone().mm();
            // How far the opening, at `high`, reaches past the corner's side at that height.
            let mut found = |reaches: f64, high: f64| {
                let from = if leans {
                    31.0 + (20.0 - high) / 3.0 - reaches * slope / 3.0
                } else {
                    32.0 - reaches
                };
                let other = block([from, 22.2, 10.0], [3.0, 0.6, high - 10.0], cx);
                let top = (other.faces())
                    .find(|&f| outward_plane(f).is_some_and(|(_, n)| n.z > 0.9))
                    .unwrap();
                match piece.wall((&other, &sides([top.id()].into())), 1.0, work, cx) {
                    Ok(_) => false,
                    Err(Unsplit::Named(ShellWhy::OpeningLost { face })) => {
                        assert_eq!(face, piece.face.id());
                        true
                    }
                    Err(e) => panic!("not named, a step: {}", matches!(e, Unsplit::Step(_))),
                }
            };
            for (reaches, high, want) in [
                (0.1, 19.5, true),
                (2.0 * zone, 19.5, true),
                (0.5 * zone, 19.5, false),
                (-0.5 * zone, 19.5, false),
                (-0.1, 19.5, false),
                (0.1, 18.9, false),
                (0.1, 19.0 + 2.0 * zone, true),
                (0.1, 19.0 + 0.5 * zone, false),
            ] {
                assert_eq!(found(reaches, high), want, "{leans} {reaches} {high}");
            }
        }
    }

    fn sized(b: &Brep) -> f64 {
        let (exact, stop) = (RelAccuracy::new(1e-12).unwrap(), Stop::new());
        let budget = &mut Budget::unlimited();
        volume(b, exact, &mut Scratch::new(), budget, &stop)
            .unwrap()
            .value
    }

    /// Row PF7690: under a wall of 2 the floored bore grows 2 past its floor and the other begins
    /// `off - 4` past it. At 7 a millimetre lies between them, though their axes end 7 apart and the
    /// grown radii add to 8; at 5 they share the millimetre from 1 to 2. At 6 they touch, and
    /// a tenth to either side of that they overlap or do not.
    #[test]
    fn grown_bores_overlap_only_past_the_moved_floor() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        for (off, want) in [
            (7.0, false),
            (6.1, false),
            (6.0, false),
            (5.9, true),
            (5.0, true),
        ] {
            let body = floored_beside_through(off, cx);
            let got = bores_meet(&body, &BTreeSet::new(), -2.0, cx).unwrap();
            assert_eq!(got, want, "second axis {off} past the floor");
        }
    }

    /// Row PF7689: in a 40 cube walled by 1, a bore of 19.5 along z grown to 20.5 passes the sunk
    /// sides at 19, run through or to a flat floor; one of 10 does not. A pin standing in a blind
    /// bore is inside the grown radius and no wall broken through, its top open or not (1290H).
    #[test]
    fn a_grown_bore_breaks_out_through_a_wall_and_not_through_its_own_pin() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let none = BTreeSet::new();
        for (r, deep, want) in [
            (19.5, 40.0, true),
            (19.5, 20.0, true),
            (10.0, 40.0, false),
            (10.0, 20.0, false),
        ] {
            let body = drilled(&[([20.0, 20.0, 0.0], Vec3::Z, r, deep)], cx);
            let got = breaks_out(&body, &none, -1.0, cx).unwrap();
            assert_eq!(got, want, "bore {r}, {deep} deep");
        }
        let blind = drilled(&[([20.0, 20.0, 0.0], Vec3::Z, 10.0, 20.0)], cx);
        let at = Frame::new([20.0, 20.0, 8.0].into(), Vec3::Z, Vec3::X).unwrap();
        let pin = scx_make::cylinder(&at, mm(4.0), mm(14.0), cx).unwrap().body;
        let body = boolean(&blind, &pin, BooleanOp::Union, cx).unwrap().body;
        let top: BTreeSet<FaceId> = body
            .faces()
            .filter(|f| outward_plane(*f).is_some_and(|(at, _)| (at.z - 8.0).abs() < 1.0e-9))
            .map(Face::id)
            .collect();
        assert_eq!(top.len(), 1);
        for opened in [&none, &top] {
            assert!(!breaks_out(&body, opened, -1.0, cx).unwrap());
        }
    }

    /// Row PF7690: a depth is a lower bound that pays for the rounding of its place. The point
    /// is 1e-3 inside the plane at both scales; at 1e13 a coordinate is held to 2e-3, so no
    /// depth is proved there.
    #[test]
    fn a_depth_far_out_pays_for_its_rounding() {
        let side = Limit::Flat {
            at: Point3::new(0.0, 0.0, 0.0),
            normal: Vec3::new(0.6, 0.8, 0.0),
            out: 1.0e-3,
        };
        let depth = |far: f64| side.slack(Point3::new(0.8 * far, -0.6 * far, 0.0));
        assert!(0.999e-3 < depth(1.0) && depth(1.0) <= 1.0e-3);
        assert!(depth(1.0e13) < 0.0);
    }

    /// Row PF7690: with a step out of a corner, a hollow shut inside, or a hollow the through
    /// bore runs into, the body without its bores is not the intersection of its sides.
    #[test]
    fn a_body_that_is_not_convex_without_its_bores_is_not_proved() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let none = BTreeSet::new();
        let body = floored_beside_through(5.0, cx);
        for (corner, size) in [
            ([30.0, 30.0, 30.0], 20.0),
            ([30.0, 30.0, 30.0], 5.0),
            ([22.0, 17.0, 28.0], 6.0),
        ] {
            let at = Frame::new(corner.into(), Vec3::Z, Vec3::X).unwrap();
            let tool = scx_make::block(&at, [mm(size); 3], cx).unwrap().body;
            let cut = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body;
            assert!(!bores_meet(&cut, &none, -2.0, cx).unwrap(), "{corner:?}");
        }
    }

    /// The walk over the edges is stopped on those it passes over too, which charge nothing: here all
    /// of them, as every face is gone.
    #[test]
    fn the_convexity_walk_stops_on_edges_it_passes_over() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let body = floored_beside_through(5.0, &mut plain.cx(&doc));
        let gone: BTreeSet<FaceId> = body.faces().map(Face::id).collect();
        let (mut budget, stop) = (Budget::new(0), Stop::new());
        assert!(!convex_without(&body, &gone, &mut budget, &stop).unwrap());
        stop.set();
        let stopped = convex_without(&body, &gone, &mut budget, &stop);
        assert!(matches!(stopped, Err(OffsetError::Stopped)));
        assert_eq!(budget.used(), 0);
    }

    /// Rows PF7690, PF7865: two bores of radius 3 and 18 deep, the second's axis 6 past the
    /// first's floor and its own floor 2 above the first's axis, share a point once grown by 2.
    /// Half way between the two floors is none: it is past the first's moved floor. Both are
    /// pockets whichever of the two drilled faces is read first, and whichever bore is cut
    /// first.
    #[test]
    fn both_bores_are_pockets_whichever_drilled_face_is_read_first() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let none = BTreeSet::new();
        // The pair, and its images with x and z changed over and drilled from the far sides.
        let pairs = [
            [
                ([0.0, 20.0, 20.0], Vec3::X, 3.0, 18.0),
                ([24.0, 20.0, 40.0], -Vec3::Z, 3.0, 18.0),
            ],
            [
                ([20.0, 20.0, 0.0], Vec3::Z, 3.0, 18.0),
                ([40.0, 20.0, 24.0], -Vec3::X, 3.0, 18.0),
            ],
            [
                ([40.0, 20.0, 20.0], -Vec3::X, 3.0, 18.0),
                ([16.0, 20.0, 0.0], Vec3::Z, 3.0, 18.0),
            ],
        ];
        for [a, b] in pairs {
            for bores in [[a, b], [b, a]] {
                let body = drilled(&bores, cx);
                let found = pockets(&body, cx).unwrap();
                let sizes: Vec<_> = found.iter().map(|f| (f.faces.len(), f.through)).collect();
                assert_eq!(sizes, [(2, false); 2], "{bores:?}");
                assert!(bores_meet(&body, &none, -2.0, cx).unwrap(), "{bores:?}");
            }
        }
    }

    /// Row PF7865: a bore run through leaves by a hole of the far side, and is one pocket of
    /// its wall alone beside a floored one, whichever of them is cut first and whichever side
    /// it is drilled from.
    #[test]
    fn a_bore_run_through_is_a_pocket_beside_a_floored_one() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let floored = ([0.0, 20.0, 20.0], Vec3::X, 2.0, 20.0);
        for through in [
            ([25.0, 20.0, 0.0], Vec3::Z, 2.0, 40.0),
            ([25.0, 20.0, 40.0], -Vec3::Z, 2.0, 40.0),
            ([25.0, 0.0, 20.0], Vec3::Y, 2.0, 40.0),
        ] {
            for bores in [[floored, through], [through, floored]] {
                let body = drilled(&bores, cx);
                let found = pockets(&body, cx).unwrap();
                let mut sizes: Vec<_> = found.iter().map(|f| (f.faces.len(), f.through)).collect();
                sizes.sort_unstable();
                assert_eq!(sizes, [(1, true), (2, false)], "{bores:?}");
                assert!(
                    bores_meet(&body, &BTreeSet::new(), -2.0, cx).unwrap(),
                    "{bores:?}"
                );
            }
        }
    }
}
