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
//! edge is smooth in `B` as in the body, and both offsets keep it so. So is a round on a net (row
//! `PF13495`), where a flat face it is tangent to shows it hollow ([`hollow_net`]): the round of a tunnel
//! that climbs. Two faces of a notch may meet in a convex edge too, as the halves of a tunnel do where it
//! starts to climb: that is a concave edge of `B`, and both offsets meet there. A notch joined so whose
//! deletion refuses is not split off, as a pocket is not.
//! The cylinder of a cross hole (below) is a notch alone, its whole rim convex (row `PF14087`).
//!
//! **Caps** (rows `PF9004`, `PF10155`). A lump's faces are the pockets' own walls and its caps,
//! where the pockets open through `A`. A cap that moves out by the wall takes too much at a sharp
//! corner of the pocket: the mitre, longer than the wall, runs on past the cap into whatever of `A`
//! stands beside it (a boss's column). And a pad's side cut by a slot's round end would pass the
//! tangent edge from the end onto the flat wall. A closed flat cap that no wall leans past stays
//! ([`resting`]). A cap may be one face with walls of the pocket in its plane
//! (row `PF11361`, [`records`]). Where it stays, each of those has its thickness taken off as a
//! closed piece of a side has ([`Piece::wall`]), and nothing is taken over the rest of the cap. Where
//! no such prism is made for one, as beside a wall that leans, the lump is grown once more with the
//! whole face, and of what that takes besides, the pieces over that wall are taken off and those
//! clear of it stay ([`behind`]): it is refused by name where a piece may be of both. No wall comes out thinner for it: let a point of `A`'s inset outside the grown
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
//! What it covers besides is the mitre again, long where the wall leans far. Of that, a piece whose
//! intersection with the lump grown by `t` to round edges, all its faces moved, comes out empty stays
//! (row `PF11498`, [`over_caps`]). Any other is taken whole, with what of it no wall asks for.
//!
//! Where a corner of the lump comes out past the wall that hid it, nothing of the body ends it, and a stub of wall would
//! stand in the hollow along it, past the face that ends it. The split is refused by name ([`corner_runs_on`]).
//!
//! What is taken so and is asked for by no wall may stand in the hollow: a cap that meets a wall at a sharp angle runs
//! on far past it, and a wall came out 24 mm^3 too thick. The hollow then ends on the plane the cap moved to, where
//! no wall of the body puts it, and the split is refused by name ([`on_no_wall`]).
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
//! A cap that moves may narrow an opening. It is refused by name (row `PF10834`,
//! [`under_opening`]) beside one that a wall of the pocket's own lies in one surface with. Such a
//! wall asks for its thickness behind itself; past its rim, over a concave edge of `A`, the same
//! surface is open and asks for none, so what the cap grows by there may stand under the opening.
//! An edge whose turn is not read, or not decided, counts as concave. The V between the
//! overlapping mouths of two bars is so filled up to where the bars meet, and their round sides,
//! caps that are not flat, moved out under both mouths. A wall that is not in the opening's
//! surface may lean past the cap, and then needs what the cap grows by (a level cap beside a
//! sloping opening, above); a pocket with a wall of each kind is refused, though it may need that
//! growth. Two net records that are not equal are not read as one surface, and a wall with no box
//! is not read: such a shell is not refused.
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
//! **Cross holes** (row `PF14087`). A hole across a round bar, its axis `d` from the bar's, is a notch of
//! one face where it cuts the bar's rim as well. Its wall meets the bar's side in two curves while `d + b < r`, in one that
//! crosses itself at `d + b = r` and in one without a crossing past that. The grown hole and the moved side
//! have `d + b + 2 t` against `r`, so a wall `t` may take the one kind to another, and the offset face by
//! face, which keeps the body's edges, has none for it. That is read from the two cylinders before any offset
//! ([`CrossHoles`]), at the place nearest both axes, and only where both faces reach it. The split is then the
//! shell's only route.
//!
//! **Holes that touch** (row `PF12294`). Where the body touches itself along an edge at a pocket's wall
//! ([`touching`]) the split is the shell's only route too, for the same reason: grown by any wall
//! the materials either side of the line overlap. The holes are taken off a copy of the body where they
//! stand apart, and their material is two lumps that share the line, each grown alone. The line stays
//! on the shell as it is on the body, the wall away from the cavity.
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

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, NoItems, boolean, uncontacted};
use scx_brep::op::{Cx, Done, Event, Report, Warning, WarningKind};
use scx_brep::{
    Brep, Changes, Document, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, LoopRecord, Origin,
    PartError, RegionId, UseGeom, UvSide, Vertex, VertexId,
};
use scx_local::{LocalDefect, LocalError};
use scx_make::{ExtrudeFaces, Made, MakeError, Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::eft::{two_prod, two_sum};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;
use scx_surface::{Surface, same_surface};

use crate::caps::{Walls, Work as CapWork};
use crate::consumed::extent_by;
use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported, ShellWhy};
use crate::join::{
    Join, Offset, counted, offset_body_by, offset_faces_opened, pay_outline, plane_loops_reading,
};
use crate::landing::Landed;
use crate::shell::{Outer, Shelled, no_new_contact, opened_a_line, solid_boolean};
use crate::thin::outward_plane;
use crate::thread_bands::{Groove, Turns, Work, band_of, turns};

/// The loops of the faces a reading comes back to, each face read once.
#[derive(Default)]
struct Outlines {
    faces: BTreeMap<FaceId, Outline>,
}

/// A face's loops: their edges, the loops each edge is on in order, and which loops run as holes.
struct Outline {
    rims: Vec<BTreeSet<EdgeId>>,
    on: BTreeMap<EdgeId, Vec<usize>>,
    /// Whether each loop runs as an outer one.
    outer: Vec<Option<bool>>,
    /// Whether one of them does.
    has_outer: bool,
}

impl Outlines {
    /// The outline of `face`; a unit of `work` for each edge use of a face not read yet.
    fn of(
        &mut self,
        body: &Brep,
        face: FaceId,
        work: &mut CapWork<'_>,
    ) -> Result<Option<&Outline>, OffsetError> {
        Ok(match self.faces.entry(face) {
            Entry::Occupied(read) => Some(read.into_mut()),
            Entry::Vacant(slot) => {
                let Some(f) = body.face(face) else {
                    return Ok(None);
                };
                pay_for(f, work)?;
                let mut on: BTreeMap<EdgeId, Vec<usize>> = BTreeMap::new();
                let mut rims = Vec::new();
                let mut outer = Vec::new();
                for (i, l) in f.loops().enumerate() {
                    let rim: BTreeSet<EdgeId> = l.uses().map(|u| u.edge().id()).collect();
                    for &e in &rim {
                        on.entry(e).or_default().push(i);
                    }
                    rims.push(rim);
                    outer.push(runs_outer(l.record(), f.surface(), work)?);
                }
                let has_outer = outer.contains(&Some(true));
                Some(slot.insert(Outline {
                    rims,
                    on,
                    outer,
                    has_outer,
                }))
            }
        })
    }
}

impl Outline {
    /// The first loop `e` is on.
    fn loop_of(&self, e: EdgeId) -> Option<usize> {
        self.on.get(&e)?.first().copied()
    }

    /// Whether loop `lp` is a hole of the face that leaves the face its outer loop when dropped: it
    /// runs as a hole does (`is_outer` is `Some(false)`) and another loop of the face runs as the
    /// outer one (`Some(true)`). A through feature's far rim is such a loop (module docs); a tube's
    /// end circles, which close in no uv region, are not.
    fn hole(&self, lp: usize) -> bool {
        self.outer.get(lp) == Some(&Some(false)) && self.has_outer
    }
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
///
/// All of it out of `look`.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn pockets(
    body: &Brep,
    look: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<Feature>>, OffsetError> {
    pockets_on(body, &BTreeSet::new(), &mut work_of(look, cx.stop))
}

/// The pockets a split takes off, and the body they are read on. Where the body touches itself along an
/// edge that is a copy with the touches parted ([`scx_local::touches_apart`]): holes that touch are a
/// feature each there, as their materials are two lumps that share no more than the line (row
/// `PF12294`). Read once, and handed on to what comes of it.
pub(crate) struct Pockets {
    /// The parted copy, `None` where the body itself was read.
    apart: Option<Brep>,
    /// As [`pockets`].
    found: Option<Vec<Feature>>,
}

impl Pockets {
    /// Reads them, each of `holes` alone as a notch too ([`notches`]): the look for a touch and the whole
    /// reading out of `look`.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
    fn of(
        body: &Brep,
        holes: &BTreeSet<FaceId>,
        look: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Self, OffsetError> {
        let apart = scx_local::touches_apart(body, look, cx).map_err(OffsetError::of_read)?;
        let Some((apart, _)) = apart else {
            // A stop set while the convexity reads ran is the split's (row `PF5346`), and so is a spent
            // budget: neither is a decline.
            let found = pockets_on(body, holes, &mut work_of(look, cx.stop))?;
            return Ok(Self { apart: None, found });
        };
        Self::on_copy(apart, holes, look, cx)
    }

    /// [`Pockets::of`] a body whose touches are parted in `apart`.
    fn on_copy(
        apart: Brep,
        holes: &BTreeSet<FaceId>,
        look: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Self, OffsetError> {
        let work = &mut CapWork {
            budget: look,
            stop: cx.stop,
        };
        let found = pockets_on(&apart, holes, work)?;
        Ok(Self {
            apart: Some(apart),
            found,
        })
    }
}

/// Whether an edge of `body` is convex along its whole length, `seen` what was asked before. An edge that
/// cannot be read is not; the stop and the spent budget are no answer.
fn convex(
    body: &Brep,
    e: EdgeId,
    seen: &mut BTreeMap<EdgeId, bool>,
    work: &mut CapWork<'_>,
) -> Result<bool, OffsetError> {
    if let Some(&known) = seen.get(&e) {
        return Ok(known);
    }
    let is = side_along(body, e, work)? == Some(ConvexAlong::Convex);
    seen.insert(e, is);
    Ok(is)
}

/// How `body` turns along `e`, `None` where it is not read.
fn side_along(
    body: &Brep,
    e: EdgeId,
    work: &mut CapWork<'_>,
) -> Result<Option<ConvexAlong>, OffsetError> {
    match convex_along(body, e, EFF_ZERO_RAD, work.budget, work.stop) {
        Ok(is) => Ok(Some(is)),
        Err(e) => OffsetError::of_spent(e.kind()).map_or(Ok(None), Err),
    }
}

/// [`pockets`], with each of `holes` alone as a notch, a unit of `work` for each edge use looked at, and what the convexity of an edge costs.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
fn pockets_on(
    body: &Brep,
    holes: &BTreeSet<FaceId>,
    work: &mut CapWork<'_>,
) -> Result<Option<Vec<Feature>>, OffsetError> {
    let mut found: Vec<Feature> = Vec::new();
    let mut outlines = Outlines::default();
    let mut seen: BTreeMap<EdgeId, bool> = BTreeMap::new();
    pay(work, count(body.face_slots()))?;
    let mut taken: BTreeSet<FaceId> = BTreeSet::new();
    let total = body.faces().len();
    for f in body.faces() {
        let fid = f.id();
        if taken.contains(&fid) {
            continue;
        }
        pay_for(f, work)?;
        let loops = f.loops().count();
        for lp in f.loops() {
            // A proved outer loop cannot start this pocket flood: the face stays, and needs it.
            if runs_outer(lp.record(), f.surface(), work)? == Some(true) {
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
                pay_for(gf, work)?;
                for u in gf.uses() {
                    let e = u.edge();
                    for x in e.fins() {
                        if x.face == fid {
                            // An edge shared with `F` must lie on this loop.
                            bounded &= rim.contains(&e.id());
                        } else if x.face == g || piece.contains(&x.face) {
                        } else if let Some((at, _)) = far.get(&x.face) {
                            // A far rim face is left across that one loop only.
                            let outline = outlines.of(body, x.face, work)?;
                            bounded &= outline
                                .and_then(|o| o.rims.get(*at))
                                .is_some_and(|rim| rim.contains(&e.id()));
                        } else {
                            // A hole loop with no convex edge (a boss's foot) is
                            // crossed: the face beyond belongs to the piece.
                            let outline = outlines.of(body, x.face, work)?;
                            let hole = outline.and_then(|o| {
                                let at = o.loop_of(e.id()).filter(|&at| o.hole(at))?;
                                Some((at, o.rims.get(at)?.clone()))
                            });
                            let mut rim_convex = false;
                            for &d in hole.iter().flat_map(|(_, edges)| edges) {
                                rim_convex = convex(body, d, &mut seen, work)?;
                                if rim_convex {
                                    break;
                                }
                            }
                            match hole {
                                Some(hole) if rim_convex => {
                                    far.insert(x.face, hole);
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
            let mut opens = true;
            for &e in &rim {
                opens = opens && convex(body, e, &mut seen, work)?;
            }
            if opens {
                for &d in far.values().flat_map(|(_, edges)| edges) {
                    if !convex(body, d, &mut seen, work)? {
                        return Ok(None);
                    }
                }
                taken.extend(piece.iter().copied());
                found.push(Feature {
                    faces: piece.into_iter().collect(),
                    through: !far.is_empty(),
                });
            }
        }
    }
    found.extend(notches(body, &taken, holes, work)?);
    Ok(Some(found))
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

/// Whether `face`, on a net, is a hollow round beside `flat`, a flat face it is tangent to: its control
/// points, and so the surface, lie on the open side of that plane, and not all in it. The net's points
/// are charged before they are read.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
fn hollow_net(
    body: &Brep,
    face: Face<'_>,
    flat: Face<'_>,
    work: &mut CapWork<'_>,
) -> Result<bool, OffsetError> {
    let Surface::Nurbs(net) = face.surface() else {
        return Ok(false);
    };
    let Some((o, n)) = crate::between::outward_flat(flat, work.budget, work.stop)? else {
        return Ok(false);
    };
    let points = net.points().points();
    pay(work, count(points.len()))?;
    let zone = body.resolution().zone().mm();
    let mut most = 0.0_f64;
    for &[x, y, z] in points {
        let out = (Point3::new(x, y, z) - o).dot(n);
        if out.is_nan() || out < -zone {
            return Ok(false);
        }
        most = most.max(out);
    }
    Ok(most > zone)
}

/// The notches of `body` among faces no pocket took (module docs, **Notches**): each set of
/// two or more faces joined by edges concave along their whole length, or tangent along it to a
/// hollow round ([`hollow_round`], [`hollow_net`]), or one of `holes` alone, every edge it shares
/// with the rest of the body convex along its whole length, with something of the body left
/// beside it. Each is a feature that leaves the body across several faces, so one
/// whose deletion refuses stays in `A` (as a through feature does).
fn notches(
    body: &Brep,
    taken: &BTreeSet<FaceId>,
    holes: &BTreeSet<FaceId>,
    work: &mut CapWork<'_>,
) -> Result<Vec<Feature>, OffsetError> {
    // Each edge's side, asked once; `None` where it is not read. Convex bounds a notch, concave
    // joins one, tangent joins one at a hollow round; any other answer does neither.
    let mut seen: BTreeMap<EdgeId, Option<ConvexAlong>> = BTreeMap::new();
    let mut along = |e: EdgeId, work: &mut CapWork<'_>| -> Result<_, OffsetError> {
        if let Some(&known) = seen.get(&e) {
            return Ok(known);
        }
        let side = side_along(body, e, work)?;
        seen.insert(e, side);
        Ok(side)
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
            pay_for(gf, work)?;
            for u in gf.uses() {
                let e = u.edge();
                for x in e.fins() {
                    if x.face == g || piece.contains(&x.face) {
                        continue;
                    }
                    let turns = along(e.id(), work)?;
                    let tangent = match body.face(x.face) {
                        Some(h) if turns == Some(ConvexAlong::Tangent) => {
                            hollow_round(gf)
                                || hollow_round(h)
                                || hollow_net(body, gf, h, work)?
                                || hollow_net(body, h, gf, work)?
                        }
                        _ => false,
                    };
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
        let alone = piece.len() < 2 && !holes.contains(&f.id());
        if alone
            || piece.len() >= total
            || piece.iter().any(|g| taken.contains(g))
            || rim.is_empty()
        {
            continue;
        }
        let mut convex = true;
        for &e in &rim {
            convex = convex && along(e, work)? == Some(ConvexAlong::Convex);
        }
        if !convex {
            continue;
        }
        found.push(Feature {
            faces: piece.into_iter().collect(),
            through: !smooth,
        });
    }
    Ok(found)
}

/// The inward shell of `body` by the wall `thickness` (negative), built as the body less
/// its feature split's cavity ([`cavity`]). `None` where the body has no feature, or a step
/// refuses (the caller's refusal stands), but for a cavity that would be thinner than the resolution
/// somewhere: that is why there is no shell, and is returned. A stop, an exhausted budget or a
/// defect is returned. The threads' readings come out of `look`, as in [`cavity`]. `read` is what was
/// read of the body before ([`touching`]).
///
/// # Errors
///
/// [`OffsetError::Stopped`], an exhausted budget and a defect from any step, and the Boolean's
/// [`BooleanRefusal::ThinnerThanResolution`].
pub(crate) fn shell_by_features(
    body: &Brep,
    read: Option<Pockets>,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    thickness: Length,
    join: Join,
    look: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let Some(inner) = cavity_or_film(body, read, opened, thickness, join, look, cx)? else {
        return Ok(None);
    };
    let done = match boolean(outer.body, &inner.body, BooleanOp::Subtract, cx) {
        Ok(d) => d,
        Err(e) => return kept(OffsetError::Boolean(e)),
    };
    if let Err(e) = no_new_contact(outer.body, &done, true, look, cx.stop) {
        return kept(e);
    }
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
    // No shell is over this one: its threads' readings have a balance of their own.
    cx.own_budget(|look, cx| {
        let mut made = cavity(body, &BTreeSet::new(), thickness, join, look, cx)?;
        match &mut made {
            Some(made) => made.report.extend(Report::empty(look.used())),
            None => cx.scratch.note_unreported(look.used()),
        }
        Ok(made)
    })
}

/// A step's refusal (a geometric refusal or an unsupported case) as the split's decline
/// (`None`); a stop, an exhausted budget and a defect, wrapped at any depth (a Boolean's or a
/// local edit's inside the offset's), returned, a stop as [`OffsetError::Stopped`] (row
/// `PF5346`).
pub(crate) fn kept<T>(e: OffsetError) -> Result<Option<T>, OffsetError> {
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
/// an exhausted budget or a defect is returned. What the readings of the pockets' threads spend comes
/// out of `look`, however it ends, for the caller to report.
pub(crate) fn cavity(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    join: Join,
    look: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    match cavity_or_film(body, None, opened, thickness, join, look, cx) {
        Err(e) if is_film(&e) => Ok(None),
        made => made,
    }
}

/// Whether a step was refused for what it would leave thinner than the resolution.
const fn is_film(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Boolean(BooleanError::Refused(
            BooleanRefusal::ThinnerThanResolution { .. }
        ))
    )
}

/// [`cavity`], a step's refusal for a film ([`is_film`]) returned, `read` what was read of the body
/// before.
fn cavity_or_film(
    body: &Brep,
    read: Option<Pockets>,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    join: Join,
    look: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    if thickness.mm() >= 0.0 {
        return Ok(None);
    }
    // A feature with an open face is no feature of the shell: its faces are the wall's.
    let read = match read {
        Some(read) => read,
        None => Pockets::of(body, &BTreeSet::new(), look, cx)?,
    };
    let Some(found) = read.found else {
        return Ok(None);
    };
    let pieces: Vec<Feature> = found
        .into_iter()
        .filter(|p| p.faces.iter().all(|f| !opened.contains(f)))
        .collect();
    let not = Chosen::Not;
    let on = (body, read.apart.as_ref());
    match split(on, opened, thickness, join, pieces, not, look, cx) {
        Ok(made) => Ok(Some(made)),
        Err(Unsplit::NoFeature) => Ok(None),
        Err(Unsplit::Step(e)) if is_film(&e) => Err(e),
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
    look: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let pieces = landed.iter().map(|l| l.feature.clone()).collect();
    let chosen_for = Chosen::Landed(landed);
    split(
        (body, None),
        opened,
        thickness,
        Join::Extend,
        pieces,
        chosen_for,
        look,
        cx,
    )
    .map_err(chosen)
}

/// Why a split chosen from the body made no cavity, as the shell's refusal: there is no other
/// route after it.
fn chosen(e: Unsplit) -> OffsetError {
    match e {
        Unsplit::Step(e) if e.kind() == ErrorKind::Cancelled => OffsetError::Stopped,
        Unsplit::Step(e) => e,
        Unsplit::NoFeature | Unsplit::Empty => OffsetError::NoSolid,
        Unsplit::Named(why) => OffsetError::Unsupported(OffsetUnsupported::Shell(why)),
    }
}

/// What a split was chosen for up front, so that the feature it was chosen for must come off.
#[derive(Clone, Copy)]
enum Chosen<'a> {
    /// Nothing: the offset's refusal chose the split.
    Not,
    /// These features, which land ([`cavity_less`]).
    Landed(&'a [Landed]),
    /// The pocket with the thread of these two flanks, its turns run into each other
    /// ([`cavity_in_bands`]).
    Thread([FaceId; 2]),
    /// The pockets with these holes, which come out of a round side once grown ([`CrossHoles`]).
    Cross(&'a BTreeSet<FaceId>),
}

/// [`cavity`] less the features `pieces`, `chosen_for` what is said there. What the readings of the
/// lumps' threads spend comes out of `look`, for the caller to report. The body comes with the copy the
/// pieces were read on, where its touches are parted ([`Pockets`]).
fn split(
    (given, apart): (&Brep, Option<&Brep>),
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    join: Join,
    pieces: Vec<Feature>,
    chosen_for: Chosen<'_>,
    look: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, Unsplit> {
    let (landed, thread, cross) = match chosen_for {
        Chosen::Not => (&[][..], None, None),
        Chosen::Landed(landed) => (landed, None, None),
        Chosen::Thread(flanks) => (&[][..], Some(flanks), None),
        Chosen::Cross(holes) => (&[][..], None, Some(holes)),
    };
    // Holes that touch are taken off that copy: every face keeps its id there. Their material is the given
    // body's.
    let body = apart.unwrap_or(given);
    let chosen = |faces: &[FaceId]| {
        thread.is_some_and(|t| t.iter().all(|f| faces.contains(f)))
            || cross.is_some_and(|holes| faces.iter().any(|f| holes.contains(f)))
    };
    let delete = |faces: &[FaceId], cx: &mut Cx<'_>| {
        scx_local::delete_picks_alone(body, faces, cx).map_err(OffsetError::Local)
    };
    // Pockets that touch each other come off together: each stands in the reach of the other's filling
    // (row PF12294, two holes whose walls are several faces each).
    let pieces = if apart.is_some() {
        let work = &mut CapWork {
            budget: &mut *look,
            stop: cx.stop,
        };
        joined_at_a_touch(given, pieces, work)?
    } else {
        pieces.into_iter().map(|p| p.faces).collect()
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
        match delete(&piece, cx) {
            Ok(one) => {
                alone.push(piece);
                deleted.extend(one.report.kind());
            }
            Err(e) if !landed.is_empty() || chosen(&piece) => return Err(e.into()),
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
    let sides = Sides {
        ellipses: cross.is_some(),
        ..Sides::of(body, &filled.changes, opened, &gone)?
    };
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
    let asked = opened;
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
            let other = cavity(a, opened, thickness, join, look, cx).map_err(|e| sides.named(e))?;
            let made = other.ok_or(Unsplit::Step(e))?;
            cx.scratch.owe(Owed::ScxRetry, None);
            made
        }
        Err(e) => return Err(e.into()),
    };
    let (material, touching) = material_of(a, given, look, cx)?;
    if touching {
        cx.trace.event(Event::Phase("touching shell: material"));
    }
    let stop = cx.stop;
    // perf: a convexity read for each edge of the filled body's open faces, and for each lump or band
    // a look at its faces and at those edges, out of `look` as every reading here.
    let work = &mut CapWork {
        budget: &mut *look,
        stop,
    };
    let mouths = mouths(&filled.body, &sides, work)?;
    let filled_body = filled.body.clone();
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
    // Whether `of`, faces of a lump, are the chosen thread's two flanks: the material took them from
    // the body, its second operand.
    let chosen_thread = |of: [FaceId; 2]| {
        thread.is_some_and(|flanks| {
            let from = |f: FaceId, flank: FaceId| {
                (material.changes.faces.origins(f).into_iter())
                    .flat_map(|o| o.iter())
                    .any(|o| matches!(o, Origin::Operand(op, Entity::Face(x)) if op.raw() == 1 && *x == flank))
            };
            let [a, b] = flanks;
            let [f, g] = of;
            (from(f, a) && from(g, b)) || (from(f, b) && from(g, a))
        })
    };
    let mut in_bands = false;
    let mut bare = Vec::new();
    for &lump in &lumps {
        if touching {
            pay(&mut work_of(look, stop), count(material.body.edge_slots()))?;
        }
        let (b, _) = material.body.part(&[lump], cx.doc).map_err(parted)?;
        // The contact let through is one between lumps: none may be left in a lump that is grown.
        if touching
            && let Some(&at) = (scx_local::touching_edges(&b, look, stop))
                .map_err(OffsetError::of_read)?
                .first()
        {
            return Err(contact(at).into());
        }
        let work = &mut CapWork {
            budget: &mut *look,
            stop,
        };
        let came = records(&b, &material.changes, opened, work)?;
        let mut stay = resting(&b, &came, opened.len() > 1, out, work)?;
        if join == Join::Round {
            // The rounded growth of the pocket's material is all within the wall of the pocket, and so
            // of the skin: behind a wall in a cap it takes nothing but thickness, over the cap too.
            stay.retain(|f| came.get(f).is_none_or(|c| c.walls.is_empty()));
        }
        // A cap that stays and is one face with walls of the pocket: those get their own thickness.
        // perf: for each such wall the reading of its edges, a prism, an offset and a Boolean, all
        // out of `look`.
        let mut backs = Vec::new();
        let mut unbacked = Vec::new();
        for (&f, of) in came.iter().filter(|(f, _)| stay.contains(f)) {
            pay(work, 1)?;
            let mut own = Vec::new();
            let from = (&filled_body, &sides);
            for &x in &of.walls {
                pay(work, 1)?;
                let read = Piece::read(body, x, asked, &BTreeSet::new(), from, wall, work)
                    .and_then(|piece| piece.wall(from, wall, work, cx));
                match read {
                    Ok(prism) => own.push(prism),
                    Err(Unsplit::Step(e)) => {
                        kept::<()>(e)?;
                        unbacked.push((f, x));
                    }
                    Err(Unsplit::Named(_) | Unsplit::NoFeature) => unbacked.push((f, x)),
                    Err(e @ Unsplit::Empty) => return Err(e),
                }
            }
            backs.extend(own);
        }
        let b_asks: Vec<(FaceId, Length)> = b
            .faces()
            .map(Face::id)
            .filter(|f| !stay.contains(f))
            .map(|f| (f, out))
            .collect();
        // A thread whose grown turns run into each other is grown and taken off in bands.
        // perf: an offset and a Boolean a band, for a thread whose turns meet; for any other lump
        // with a thread the reading of its turns, and for the rest nothing.
        let moved = |f| if stay.contains(&f) { 0.0 } else { out.mm() };
        let read = match join {
            Join::Extend => {
                let work = &mut Work {
                    budget: &mut *look,
                    stop: cx.stop,
                };
                turns(&b, Groove::Material, moved, work)?
            }
            // Rounded edges take one distance on all faces.
            Join::Round => None,
        };
        let take_off = |made: Done<Offset>,
                        asks: &[(FaceId, Length)],
                        budget: &mut Budget,
                        cx: &mut Cx<'_>| {
            let grown = offset_body_by(&b, asks, join, cx)?;
            let grown = crate::apex::capped(&b, asks, join, grown, cx)?;
            let work = &mut CapWork { budget, stop };
            let lump = (&b, asks, &grown.body);
            if let Some(face) = under_opening(&mouths, &came, lump, work)? {
                return Err(Unsplit::Named(ShellWhy::OpeningLost { face }));
            }
            let less = solid_boolean(&made.body, &grown.body, BooleanOp::Subtract, cx)
                .map_err(OffsetError::Boolean)?;
            let mut made = made;
            made.report.extend(grown.report);
            Ok::<_, Unsplit>(made.then(less.kind()))
        };
        for back in backs {
            made.report.extend(back.report);
            made = less_on(made, &back.body, look, cx)?;
        }
        let Some(Turns::Meet { flanks, bands }) = read else {
            if join == Join::Extend && unbacked.is_empty() {
                let work = &mut CapWork {
                    budget: &mut *look,
                    stop,
                };
                let caps = moved_caps(&b, &came, &stay, work)?;
                if stands_past(&made.body, &caps, work)? {
                    let lump = (&b, b_asks.as_slice(), &came);
                    made = over_caps(made, lump, &caps, &mut bare, &mouths, look, cx)?;
                    continue;
                }
            }
            made = take_off(made, &b_asks, look, cx)?;
            if !unbacked.is_empty() {
                let mut asks = b_asks;
                let whole: BTreeSet<FaceId> = unbacked.iter().map(|&(f, _)| f).collect();
                asks.extend(whole.into_iter().map(|f| (f, out)));
                let lump = (&b, asks.as_slice(), &came);
                made = behind(
                    made,
                    (body, asked),
                    &unbacked,
                    lump,
                    &mouths,
                    (join, wall),
                    look,
                    cx,
                )?;
            }
            continue;
        };
        in_bands |= chosen_thread(flanks);
        if let Some(&(_, face)) = unbacked.first() {
            return Err(Unsplit::Named(ShellWhy::WallInCap { face }));
        }
        // One band's moves at a time.
        for by in bands.moves() {
            let work = &mut Work {
                budget: &mut *look,
                stop: cx.stop,
            };
            let asks = band_of(&b_asks, flanks, by, work)?;
            made = take_off(made, &asks, look, cx)?;
        }
    }
    if let Some([face, _]) = thread
        && !in_bands
    {
        return Err(Unsplit::Named(ShellWhy::ThreadTurnsMeet { face }));
    }
    for wall in walls {
        made.report.extend(wall.report);
        let less = solid_boolean(&made.body, &wall.body, BooleanOp::Subtract, cx)
            .map_err(OffsetError::Boolean)?;
        made = made.then(less.kind());
    }
    let work = &mut work_of(look, stop);
    if on_no_wall(&made.body, (body, &bare), work)?
        || (join == Join::Extend && corner_runs_on(&made.body, (body, asked, wall), work)?)
    {
        return Err(
            OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                faces: Vec::new(),
                cause: None,
            })
            .into(),
        );
    }
    // The identity's cavity is empty: the grown pockets cover the body's inward offset, so
    // the walls cross everywhere and no cavity stays (a cup whose floor and walls are both
    // thinner than twice the wall, row PF6018). The shell has no cavity to cut.
    if !made.body.regions().any(scx_brep::Region::is_solid) {
        return Err(Unsplit::Empty);
    }
    Ok(made)
}

/// The faces of `pieces`, those of pockets that touch each other along an edge of `body` as one. Each
/// piece, and each fin at such an edge, is a unit of `work`.
fn joined_at_a_touch(
    body: &Brep,
    pieces: Vec<Feature>,
    work: &mut CapWork<'_>,
) -> Result<Vec<Vec<FaceId>>, OffsetError> {
    // the piece each face is of, and the group each piece is in: the first piece of it
    let mut of: BTreeMap<FaceId, usize> = BTreeMap::new();
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut group: BTreeMap<usize, usize> = BTreeMap::new();
    for (i, piece) in pieces.iter().enumerate() {
        pay(work, 1)?;
        of.extend(piece.faces.iter().map(|&f| (f, i)));
        groups.insert(i, vec![i]);
        group.insert(i, i);
    }
    let touching = scx_local::touching_edges(body, work.budget, work.stop);
    let touching = touching.map_err(OffsetError::of_read)?;
    for e in touching.into_iter().filter_map(|e| body.edge(e)) {
        let mut first = None;
        for fin in e.fins() {
            pay(work, 1)?;
            let Some(&g) = of.get(&fin.face).and_then(|i| group.get(i)) else {
                continue;
            };
            let Some(f) = first.filter(|&f| f != g) else {
                first = Some(g);
                continue;
            };
            let (into, from) = (g.min(f), g.max(f));
            let moved = groups.remove(&from).unwrap_or_default();
            pay(work, count(moved.len()))?;
            group.extend(moved.iter().map(|&i| (i, into)));
            groups.entry(into).or_default().extend(moved);
            first = Some(into);
        }
    }
    let mut faces: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
    for (i, piece) in pieces.into_iter().enumerate() {
        let g = group.get(&i).copied().unwrap_or(i);
        faces.entry(g).or_default().extend(piece.faces);
    }
    Ok(faces.into_values().collect())
}

/// The material the pockets of `body` take away from `a`, `body` with them filled, and whether its lumps
/// touch: they may along an edge `body` touches itself along, as two holes that touch do (row `PF12294`).
/// That is no more than a reason to go on: each lump is taken out alone, and [`split`] refuses one that
/// still touches itself before it is grown. Any other contact is refused here.
fn material_of(
    a: &Brep,
    body: &Brep,
    look: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Done<NoItems>, bool), OffsetError> {
    let done = boolean(a, body, BooleanOp::Subtract, cx).map_err(OffsetError::Boolean)?;
    let refused = match uncontacted(&done) {
        Ok(()) => return Ok((done, false)),
        Err(e) => OffsetError::Boolean(e),
    };
    let own = |o: &Origin| match o {
        Origin::Operand(op, Entity::Edge(e)) if op.raw() == 1 => {
            body.edge(*e).is_some_and(|e| e.fins().len() > 2)
        }
        _ => false,
    };
    let lines = scx_local::touching_edges(&done.body, look, cx.stop);
    let lines = lines.map_err(OffsetError::of_read)?;
    let mut kept = !lines.is_empty() && !opened_a_line(&done);
    for e in lines {
        let of = done.changes.edges.origins(e);
        pay(
            &mut work_of(look, cx.stop),
            1 + count(of.map_or(0, |of| of.iter().count())),
        )?;
        kept &= of.is_some_and(|of| of.iter().any(own));
    }
    if kept { Ok((done, true)) } else { Err(refused) }
}

/// The refusal of a contact along the edge `at`.
pub(crate) fn contact(at: EdgeId) -> OffsetError {
    OffsetError::Boolean(BooleanError::Unsupported(
        scx_boolean::BooleanUnsupported::NonManifold {
            at: Entity::Edge(at),
        },
    ))
}

/// The report of a step whose work is on the shell's own balance, for the caller to report: all the
/// step says, and no work a second time.
fn on_balance<T>(report: Report<T>) -> Report<T> {
    Report { work: 0, ..report }
}

/// `made` less `tool`, on `budget`.
fn less_on(
    made: Done<Offset>,
    tool: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, Unsplit> {
    let less = counted(
        budget,
        cx,
        |cx| solid_boolean(&made.body, tool, BooleanOp::Subtract, cx),
        |d| Some(&d.report),
    )?;
    let mut less = less.map_err(OffsetError::Boolean)?;
    less.report = on_balance(less.report);
    Ok(made.then(less.kind()))
}

/// The cavity `made` with the walls `unbacked` given their thickness, each the face of the lump that
/// it is one with and stays, and the body's own: no prism is made for these. The lump `b`, by its
/// records `came`, is grown once more with those faces moving too, `asks`. What that would take out
/// besides comes in pieces. One that is outside every such wall ([`walled`]) is over the cap: it is
/// cavity, and stays. One all inside is the wall's own thickness. Any other may be both, and the
/// shell is refused by name. All of it is on `budget`.
///
/// # Errors
///
/// [`ShellWhy::WallInCap`]; the steps' own.
fn behind(
    made: Done<Offset>,
    (body, opened): (&Brep, &BTreeSet<FaceId>),
    unbacked: &[(FaceId, FaceId)],
    (b, asks, came): (&Brep, &[(FaceId, Length)], &BTreeMap<FaceId, Came>),
    mouths: &[Mouth],
    (join, wall): (Join, f64),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, Unsplit> {
    let stop = cx.stop;
    let grown = counted(
        budget,
        cx,
        |cx| {
            let grown = offset_body_by(b, asks, join, cx)?;
            crate::apex::capped(b, asks, join, grown, cx)
        },
        |d| Some(&d.report),
    )??;
    let work = &mut CapWork { budget, stop };
    if let Some(face) = under_opening(mouths, came, (b, asks, &grown.body), work)? {
        return Err(Unsplit::Named(ShellWhy::OpeningLost { face }));
    }
    let more = counted(
        budget,
        cx,
        |cx| boolean(&made.body, &grown.body, BooleanOp::Intersect, cx),
        |d| Some(&d.report),
    )?
    .map_err(OffsetError::Boolean)?;
    let zone = body.resolution().zone().mm();
    let lumps = lumps_of(&more.body, &mut CapWork { budget, stop })?;
    if lumps.is_empty() {
        return Ok(made);
    }
    let mut backed = Vec::new();
    for &(_, face) in unbacked {
        let work = &mut CapWork { budget, stop };
        let named = || Unsplit::Named(ShellWhy::WallInCap { face });
        let x = body.face(face).ok_or_else(named)?;
        let plane = outward_plane(x).ok_or_else(named)?;
        let bounds = bounds(body, x, plane.1, opened, wall, work)?;
        backed.push((face, plane, bounds.ok_or_else(named)?));
    }
    let mut takes = Vec::new();
    each_piece(
        &more.body,
        &lumps,
        (cx.doc, stop),
        budget,
        |part, budget| {
            let mut open = None;
            for (face, plane, bounds) in &backed {
                match walled(&part, *plane, bounds, (wall, zone), budget, cx)? {
                    Some(true) => {
                        takes.push(part);
                        return Ok(());
                    }
                    Some(false) => {}
                    None => open = Some(*face),
                }
            }
            match open {
                Some(face) => Err(Unsplit::Named(ShellWhy::WallInCap { face })),
                None => Ok(()),
            }
        },
    )?;
    less_pieces(
        made,
        grown.report.then(more.report.kind()),
        &takes,
        budget,
        cx,
    )
}

/// The closed flat caps of the lump `b` that move, by its records `came` and the faces that `stay`, each
/// with its plane. A round one is none: what it grows by is asked for by more than a plane.
/// One that is a wall of the pocket too, under a boss over the mouth, is: that wall's own thickness is a piece
/// that the round growth meets.
///
/// # Errors
///
/// A stop or an exhausted budget: every record is paid for.
fn moved_caps(
    b: &Brep,
    came: &BTreeMap<FaceId, Came>,
    stay: &BTreeSet<FaceId>,
    work: &mut CapWork<'_>,
) -> Result<BTreeMap<FaceId, (Point3, Vec3)>, OffsetError> {
    let mut caps = BTreeMap::new();
    for (&f, c) in came {
        pay(work, 1)?;
        let cap = !c.caps.is_empty() && !c.open && !stay.contains(&f);
        if cap && let Some(plane) = b.face(f).and_then(outward_plane) {
            caps.insert(f, plane);
        }
    }
    Ok(caps)
}

/// The plane a cap of a lump moved to where what the lump grows by is taken over it ([`over_caps`]), with the
/// box of a piece taken.
struct Bare {
    at: Point3,
    n: Vec3,
    within: Extent3d,
}

/// Whether the cavity `made` ends on one of the planes `bare`, in the reach of the piece taken there: with what was
/// taken from it over a moved cap behind that face, and no wall that asks for it, as no wall of the body lies the
/// thickness before the plane of a cap that is none of its walls.
///
/// # Errors
///
/// A stop or an exhausted budget.
fn on_no_wall(
    made: &Brep,
    (body, bare): (&Brep, &[Bare]),
    work: &mut CapWork<'_>,
) -> Result<bool, OffsetError> {
    if bare.is_empty() {
        return Ok(false);
    }
    pay(work, 4 * count(body.faces().len()))?;
    let normals = || body.faces().map(|f| outward_plane(f).map(|p| p.1));
    // Where a wall leans, or is none, the split is taken as it was.
    if normals().any(|n| n.is_none()) || !crate::planar::upright(&normals().flatten()) {
        return Ok(false);
    }
    let zone = made.resolution().zone().mm();
    for f in made.faces() {
        pay(work, 1 + count(bare.len()))?;
        let Some((o, n)) = outward_plane(f) else {
            continue;
        };
        let mut on = bare.iter().filter(|b| {
            n.dot(b.n) < 0.0
                && n.cross(b.n).length() <= EFF_ZERO_RAD
                && (o - b.at).dot(b.n).abs() <= zone
        });
        // perf: a face's box only where the face is on such a plane
        if on.any(|b| {
            f.bounding_box()
                .is_none_or(|x| x.min_distance_squared(&b.within) <= zone * zone)
        }) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// An edge of the body on the line two planes cross in: from where to where it was, and how far it may reach once the
/// planes have moved.
struct Stretch {
    was: [f64; 2],
    ends: [f64; 2],
}

/// Whether a corner of the cavity `made` runs on past its end: along the line two faces of `body` cross in when they
/// have moved in by `wall` (the `open` ones stand), further than the face that ends their edge in the body, moved
/// too, where the corner has left that face past a wall beside it that is parallel to the edge. Nothing ends the
/// corner there: it stood in another slot, over whose floor the body has no such corner, and came out of that slot's
/// wall. An end on a face the corner is still on, or has left past a wall that crosses the edge, is not read, nor one
/// past a wall that stands between the corner's own two: they meet where it has closed.
///
/// # Errors
///
/// A stop or an exhausted budget.
fn corner_runs_on(
    made: &Brep,
    (body, open, wall): (&Brep, &BTreeSet<FaceId>, f64),
    work: &mut CapWork<'_>,
) -> Result<bool, OffsetError> {
    let zone = made.resolution().zone().mm();
    let same = |(o, n): (Point3, Vec3), (at, m): (Point3, Vec3)| {
        n.dot(m) > 0.0 && n.cross(m).length() <= EFF_ZERO_RAD && (o - at).dot(m).abs() <= zone
    };
    // The planes the faces of the body move to, each once, and the one each face is on.
    let mut planes: Vec<(Point3, Vec3)> = Vec::new();
    let mut on: BTreeMap<FaceId, usize> = BTreeMap::new();
    for g in body.faces() {
        pay(work, 1 + count(planes.len()))?;
        let Some((at, n)) = outward_plane(g) else {
            continue;
        };
        let by = if open.contains(&g.id()) { 0.0 } else { wall };
        let plane = (at - n * by, n);
        let i = planes.iter().position(|&p| same(plane, p));
        on.insert(g.id(), i.unwrap_or(planes.len()));
        if i.is_none() {
            planes.push(plane);
        }
    }
    let of = |i: usize| planes.get(i).copied();
    // How far each edge of the body reaches on the line its two planes cross in, by the planes beside its ends.
    let mut spans: BTreeMap<[usize; 2], Vec<Stretch>> = BTreeMap::new();
    // The faces round each corner, collected once for all the edges that end there.
    let mut rounds: BTreeMap<VertexId, Vec<FaceId>> = BTreeMap::new();
    let cut = closed_corners(body, (open, wall), (&planes, &on), &mut rounds, work)?;
    // Where a strip closes, the wall a corner goes by may be gone by then, and its edge says nothing of that corner.
    let strips = cut.is_some();
    let cut = cut.unwrap_or_default();
    // The planes the cavity has a face on, by their place in `planes`.
    let mut at: BTreeMap<FaceId, usize> = BTreeMap::new();
    for f in made.faces() {
        pay(work, 1 + count(planes.len()))?;
        if let Some(i) = outward_plane(f).and_then(|p| planes.iter().position(|&q| same(p, q))) {
            at.insert(f.id(), i);
        }
    }
    let stands: BTreeSet<usize> = at.values().copied().collect();
    // Where a strip closes, the lines of corners that end at a face they have left and that no wall covers from end to end.
    let mut hidden: BTreeSet<[usize; 2]> = BTreeSet::new();
    for e in body.edges() {
        pay(work, 1)?;
        let mut two = e.fins().map(|f| on.get(&f.face).copied());
        let (Some(Some(i)), Some(Some(j)), None) = (two.next(), two.next(), two.next()) else {
            continue;
        };
        let pair = [i.min(j), i.max(j)];
        let (Some(a), Some(b)) = (of(pair[0]), of(pair[1])) else {
            continue;
        };
        let Some(way) = a.1.cross(b.1).normalized() else {
            continue;
        };
        let way = way.as_vec();
        // No end is read but the one on a face the corner has left.
        let mut ends = [f64::NEG_INFINITY, f64::INFINITY];
        let was = [e.start(), e.end()].map(|v| v.point().to_vec().dot(way));
        // Where the corner's ends go by their faces, and the walls it has left those past.
        let (mut goes, mut past) = (was, Vec::new());
        for (k, (v, far)) in [(e.start(), e.end()), (e.end(), e.start())]
            .into_iter()
            .enumerate()
        {
            let low = v.point().to_vec().dot(way) < far.point().to_vec().dot(way);
            let Some(c) = third_face(v, pair, &on, &mut rounds, work)? else {
                continue;
            };
            let (Some(face), Some(third)) = (body.face(c), on.get(&c).copied().and_then(of)) else {
                continue;
            };
            let Some(end) = planes_meet([a, b, third]) else {
                continue;
            };
            if let Some(to) = goes.get_mut(k) {
                *to = end.to_vec().dot(way);
            }
            let mut left = false;
            for u in face.loops().flat_map(scx_brep::Loop::uses) {
                pay(work, 1)?;
                for f in u.edge().fins().filter(|f| f.face != c) {
                    let Some((d, by)) = (on.get(&f.face).copied().and_then(of))
                        .zip(Some(if open.contains(&f.face) { 0.0 } else { wall }))
                    else {
                        continue;
                    };
                    if left
                        || d.1.dot(way).abs() > EFF_ZERO_RAD
                        || (v.point() - (d.0 + d.1 * by)).dot(d.1) <= zone
                        || (end - d.0).dot(d.1) >= -zone
                    {
                        continue;
                    }
                    // The corner goes by the wall itself, not by the plane it lies on: where it crosses that plane, it is
                    // between the ends the wall's edge on the face has by then.
                    let before = (v.point() - (d.0 + d.1 * by)).dot(d.1);
                    let part = before / (before - (end - d.0).dot(d.1));
                    let here = v.point() + (end - v.point()) * part;
                    let two = [on.get(&c), on.get(&f.face)].map(Option::<&usize>::copied);
                    let [Some(i), Some(j)] = two else { continue };
                    let mut inside = true;
                    let e = u.edge();
                    for (x, o) in [(e.start(), e.end()), (e.end(), e.start())] {
                        // An end that is no corner of three planes bounds nothing.
                        let to = third_face(x, [i, j], &on, &mut rounds, work)?
                            .and_then(|n| of(on.get(&n).copied()?))
                            .and_then(|n| planes_meet([third, d, n]));
                        let Some(to) = to else { continue };
                        let at = x.point() + (to - x.point()) * part;
                        let along = o.point() - x.point();
                        inside &= (here - at).dot(along) >= -zone * along.length();
                    }
                    if !inside && !strips {
                        continue;
                    }
                    // A wall between the two of the corner that closes leaves them to meet beyond it. Where a strip closes,
                    // one the cavity still has has not.
                    let mut beside = [false; 2];
                    for x in body.face(f.face).into_iter().flat_map(Face::loops) {
                        for x in x.uses() {
                            pay(work, 1)?;
                            for o in x.edge().fins().filter(|o| o.face != f.face) {
                                let k = on.get(&o.face);
                                beside[0] |= k == Some(&pair[0]);
                                beside[1] |= k == Some(&pair[1]);
                            }
                        }
                    }
                    left = beside != [true; 2]
                        || strips && on.get(&f.face).is_some_and(|k| stands.contains(k));
                    // Past an open face the corner is out in the opening, and behind no wall.
                    if left && !open.contains(&f.face) {
                        past.extend(on.get(&f.face).copied());
                    }
                }
            }
            if left {
                let s = end.to_vec().dot(way);
                if low {
                    ends[0] = s;
                } else {
                    ends[1] = s;
                }
            }
        }
        if strips && !past.is_empty() {
            let goes = if was[0] < was[1] {
                goes
            } else {
                [goes[1], goes[0]]
            };
            // A corner whose ends have passed each other is gone.
            let mut covered = goes[1] <= goes[0];
            for f in made.faces() {
                pay(work, 1)?;
                // perf: the walls it went past only
                if covered || !at.get(&f.id()).is_some_and(|k| past.contains(k)) {
                    continue;
                }
                let mut over = [f64::INFINITY, f64::NEG_INFINITY];
                for u in f.loops().flat_map(scx_brep::Loop::uses) {
                    pay(work, 1)?;
                    let z = u.start().point().to_vec().dot(way);
                    over = [over[0].min(z), over[1].max(z)];
                }
                covered = over[0] <= goes[0] + 4.0 * zone && over[1] >= goes[1] - 4.0 * zone;
            }
            if !covered {
                hidden.insert(pair);
            }
        }
        for &(v, to) in cut.get(&e.id()).into_iter().flatten() {
            pay(work, 1)?;
            let to = to.dot(way);
            if (was[0] < was[1]) == (e.start().id() == v) {
                ends[0] = ends[0].max(to);
            } else {
                ends[1] = ends[1].min(to);
            }
        }
        let was = [was[0].min(was[1]), was[0].max(was[1])];
        spans.entry(pair).or_default().push(Stretch { was, ends });
    }
    for e in made.edges() {
        pay(work, 1)?;
        let mut two = e.fins().filter_map(|f| at.get(&f.face).copied());
        let (Some(i), Some(j)) = (two.next(), two.next()) else {
            continue;
        };
        let pair = [i.min(j), i.max(j)];
        hidden.remove(&pair);
        let (Some(a), Some(b), Some(spans)) = (of(pair[0]), of(pair[1]), spans.get(&pair)) else {
            continue;
        };
        let Some(way) = a.1.cross(b.1).normalized() else {
            continue;
        };
        pay(work, count(spans.len()))?;
        let [s, t] = [e.start(), e.end()].map(|v| v.point().to_vec().dot(way.as_vec()));
        let (s, t) = (s.min(t), s.max(t));
        // The edges of the body that lie along this one hold it together; where none does, any one of the line may.
        let slack = 4.0 * zone;
        let on_it = |x: &&Stretch| x.was[0] < t - zone && x.was[1] > s + zone;
        let mut own: Vec<[f64; 2]> = spans.iter().filter(on_it).map(|x| x.ends).collect();
        if own.is_empty() {
            own = spans.iter().map(|x| x.ends).collect();
        }
        own.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let mut to = s;
        for [lo, hi] in own {
            if lo - slack <= to {
                to = to.max(hi + slack);
            }
        }
        if to < t {
            return Ok(true);
        }
    }
    // One that is nowhere on the cavity, and behind no one wall all the way, stands beyond several, one over the other: how
    // far its own two may reach is not told.
    Ok(!hidden.is_empty())
}

/// By edge, the ends of it that go elsewhere than to their own face, and where to.
type CutEnds = BTreeMap<EdgeId, Vec<(VertexId, Vec3)>>;

/// The edges of `body` whose corner goes as a strip beside it closes ([`crate::planar::strips_close`], #2899): at which
/// end, and how far from there it is gone once the faces have moved. The two corners at the strip's end close on one
/// another along the shorter one of their edges; past that one's far end the longer one is there still, as the corner of
/// a deep slot is under the floor of a shallower one. A lump takes its corners along as if nothing closed. `None` where no
/// strip closes.
///
/// # Errors
///
/// A stop or an exhausted budget.
fn closed_corners(
    body: &Brep,
    (open, wall): (&BTreeSet<FaceId>, f64),
    (planes, on): (&[(Point3, Vec3)], &BTreeMap<FaceId, usize>),
    rounds: &mut BTreeMap<VertexId, Vec<FaceId>>,
    work: &mut CapWork<'_>,
) -> Result<Option<CutEnds>, OffsetError> {
    let mut cut = CutEnds::new();
    pay(work, count(body.faces().len()))?;
    let asks: Vec<(FaceId, Length)> = body
        .faces()
        .map(Face::id)
        .filter(|f| !open.contains(f))
        .map(|f| (f, Length::from_mm(-wall)))
        .collect();
    let Some(closing) = crate::planar::strips_close(body, &asks, work.budget, work.stop)? else {
        return Ok(None);
    };
    let key = |p: Vec3| [p.x, p.y, p.z].map(f64::to_bits);
    pay(work, count(body.vertices().len()))?;
    let at: BTreeMap<[u64; 3], Vertex<'_>> = body
        .vertices()
        .map(|v| (key(v.point().to_vec()), v))
        .collect();
    let of = |f: FaceId| planes.get(*on.get(&f)?).copied();
    for ends in closing.ends {
        let [Some(&v), Some(&w)] = ends.map(|p| at.get(&key(p))) else {
            continue;
        };
        for x in v.edges() {
            for y in w.edges() {
                pay(work, 1)?;
                let [p, q] = [(x, v), (y, w)].map(|(e, v)| {
                    let far = if e.start().id() == v.id() {
                        e.end()
                    } else {
                        e.start()
                    };
                    (far, far.point() - v.point())
                });
                // Side by side on the face that closes between them.
                let beside = x.id() != y.id()
                    && p.1.dot(q.1) > 0.0
                    && p.1.cross(q.1).length() <= EFF_ZERO_RAD * p.1.length() * q.1.length()
                    && x.fins().any(|f| y.fins().any(|g| f.face == g.face));
                if !beside {
                    continue;
                }
                let (short, far) = if p.1.length() <= q.1.length() {
                    (x, p.0)
                } else {
                    (y, q.0)
                };
                let two: Vec<FaceId> = short.fins().map(|f| f.face).collect();
                let &[a, b] = two.as_slice() else { continue };
                let (Some(&i), Some(&j)) = (on.get(&a), on.get(&b)) else {
                    continue;
                };
                let third = third_face(far, [i, j], on, rounds, work)?;
                let to = third.and_then(|c| planes_meet([of(a)?, of(b)?, of(c)?]));
                let Some(to) = to else { continue };
                cut.entry(x.id()).or_default().push((v.id(), to.to_vec()));
                cut.entry(y.id()).or_default().push((w.id(), to.to_vec()));
            }
        }
    }
    Ok(Some(cut))
}

/// The one face at the corner `v` that is on neither of the planes `two`; `None` where there is none, or more than one.
/// `rounds` keeps the faces round each corner asked for, so that a corner of many edges is walked once.
///
/// # Errors
///
/// A stop or an exhausted budget.
fn third_face(
    v: Vertex<'_>,
    two: [usize; 2],
    on: &BTreeMap<FaceId, usize>,
    rounds: &mut BTreeMap<VertexId, Vec<FaceId>>,
    work: &mut CapWork<'_>,
) -> Result<Option<FaceId>, OffsetError> {
    let round = match rounds.entry(v.id()) {
        Entry::Occupied(o) => o.into_mut(),
        Entry::Vacant(at) => {
            let mut round: Vec<FaceId> = Vec::new();
            for x in v.edges() {
                pay(work, 1)?;
                round.extend(x.fins().map(|f| f.face));
            }
            pay(work, count(round.len()))?;
            round.sort_unstable();
            round.dedup();
            at.insert(round)
        }
    };
    let mut third = None;
    for &f in round.iter() {
        pay(work, 1)?;
        if !on.get(&f).is_some_and(|k| two.contains(k)) && third.replace(f).is_some() {
            return Ok(None);
        }
    }
    Ok(third)
}

/// The point three planes, each by a point and its normal, meet in; `None` where two of them are parallel or all go
/// one way.
pub(crate) fn planes_meet(p: [(Point3, Vec3); 3]) -> Option<Point3> {
    let [a, b, c] = p.map(|(_, n)| n);
    let [r, s, t] = p.map(|(at, n)| at.to_vec().dot(n));
    let det = a.dot(b.cross(c));
    (det.abs() > EFF_ZERO_RAD)
        .then(|| ((b.cross(c) * r + c.cross(a) * s + a.cross(b) * t) * (1.0 / det)).to_point())
}

/// Whether the cavity `made` may stand past the plane of one of `caps`: the first face of it that is
/// not known to stay within ends the search.
///
/// # Errors
///
/// A stop or an exhausted budget.
fn stands_past(
    made: &Brep,
    caps: &BTreeMap<FaceId, (Point3, Vec3)>,
    work: &mut CapWork<'_>,
) -> Result<bool, OffsetError> {
    let zone = made.resolution().zone().mm();
    for &(at, n) in caps.values() {
        for f in made.faces() {
            if reach(f, at, n, work)?.is_none_or(|[_, hi]| hi > zone) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The lump `b` with its faces `asks` moved out to sharp edges, or by one distance to round ones, on `budget`.
fn grown(
    b: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    counted(
        budget,
        cx,
        |cx| {
            let grown = offset_body_by(b, asks, join, cx)?;
            crate::apex::capped(b, asks, join, grown, cx)
        },
        |d| Some(&d.report),
    )?
}

/// The cavity `made` less the lump `b` grown by its `asks`, the closed flat faces `caps` among them, past
/// one of which the cavity stands (module docs, **Caps**, row `PF11498`); `came` are the lump's records.
///
/// What the growth takes besides that with the caps standing is read in pieces ([`excused`]). Where one
/// may stay, the growth with the caps standing is taken off, and every other piece whole. Otherwise,
/// and where that reading is refused, the whole growth is. Either way `mouths` are asked about all that is taken
/// ([`under_opening`]): with a piece taken, every cap that moved may have given it.
///
/// perf: beside the growth and the Boolean of any lump: two offsets and one Boolean, one more Boolean for each
/// piece, and one for each piece taken; where no piece stays, one more. All of it is on `budget`. A shell of 27 faces
/// with one piece takes 119 M instructions, and 61 M with the whole growth taken off unread. Of more pieces each adds
/// some 14 M where it stays and 25 M where it is taken.
///
/// # Errors
///
/// [`ShellWhy::OpeningLost`]; a refusal of the growth or of a subtraction; a stop, an exhausted budget
/// or a defect of any step.
fn over_caps(
    made: Done<Offset>,
    (b, asks, came): (&Brep, &[(FaceId, Length)], &BTreeMap<FaceId, Came>),
    caps: &BTreeMap<FaceId, (Point3, Vec3)>,
    bare: &mut Vec<Bare>,
    mouths: &[Mouth],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, Unsplit> {
    let stop = cx.stop;
    let all = grown(b, asks, Join::Extend, budget, cx)?;
    let read = excused(&made.body, (b, asks, &all), caps, budget, cx)?;
    let lump = match &read {
        Some(x) if x.takes.is_empty() => (b, x.asks.as_slice(), &x.low.body),
        _ => (b, asks, &all.body),
    };
    let taken: Vec<&Brep> = match &read {
        Some(x) => x.takes.iter().collect(),
        None => vec![&all.body],
    };
    for (f, &(at, n)) in caps {
        pay(&mut CapWork { budget, stop }, 1 + count(taken.len()))?;
        let asked = came.get(f).is_some_and(|c| !c.walls.is_empty());
        // all of them move by one distance
        let Some(&(_, by)) = asks.first().filter(|_| !asked) else {
            continue;
        };
        let at = at + n * by.mm();
        let boxes = taken.iter().filter_map(|t| t.bounding_box());
        bare.extend(boxes.map(|within| Bare { at, n, within }));
    }
    if let Some(face) = under_opening(mouths, came, lump, &mut CapWork { budget, stop })? {
        return Err(Unsplit::Named(ShellWhy::OpeningLost { face }));
    }
    let Some(Excused {
        low,
        rest,
        takes,
        said,
        ..
    }) = read
    else {
        let mut made = less_on(made, &all.body, budget, cx)?;
        made.report.extend(on_balance(all.report));
        return Ok(made);
    };
    let mut made = made.then(rest);
    made.report.extend(on_balance(low.report));
    less_excused(made, said, &takes, budget, cx)
}

/// What a lump's growth takes over its caps, told apart ([`excused`]).
struct Excused {
    /// The lump's faces that move while its flat caps stand.
    asks: Vec<(FaceId, Length)>,
    /// The lump grown by those.
    low: Done<Offset>,
    /// The cavity less that, its work on the balance already.
    rest: Done<Offset>,
    /// The pieces that are taken off besides.
    takes: Vec<Brep>,
    /// What the steps that told the pieces apart said.
    said: Report<Offset>,
}

/// The pieces that `all`, the lump `b` grown by its `asks`, takes from the cavity `made` and the growth with
/// `caps` standing does not. One stays where its intersection with the lump grown to round edges, all faces
/// moved, is made and has no solid: that is read to the resolution, by the kernel's own decisions, and proves no
/// distance. Every other one is taken whole, also what of it is clear of the wall, and one of which that is not told
/// too. `None` where no piece stays, or a step refuses.
///
/// # Errors
///
/// A stop, an exhausted budget or a defect of a step.
fn excused(
    made: &Brep,
    (b, asks, all): (&Brep, &[(FaceId, Length)], &Done<Offset>),
    caps: &BTreeMap<FaceId, (Point3, Vec3)>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Excused>, OffsetError> {
    let stop = cx.stop;
    let mut less = Vec::new();
    for &(f, by) in asks {
        pay(&mut CapWork { budget, stop }, 1)?;
        if !caps.contains_key(&f) {
            less.push((f, by));
        }
    }
    let Some(&(_, by)) = asks.first() else {
        return Ok(None);
    };
    let Some(low) = grown(b, &less, Join::Extend, budget, cx).map_or_else(kept, |d| Ok(Some(d)))?
    else {
        return Ok(None);
    };
    // The caps that stay move here too: with a face standing, the round growth lacks what is near it.
    let mut round = Vec::new();
    for f in b.faces() {
        pay(&mut CapWork { budget, stop }, 1)?;
        round.push((f.id(), by));
    }
    let Some(ball) =
        grown(b, &round, Join::Round, budget, cx).map_or_else(kept, |d| Ok(Some(d)))?
    else {
        return Ok(None);
    };
    let two = |a: &Brep, t: &Brep, op: BooleanOp, budget: &mut Budget, cx: &mut Cx<'_>| {
        let made = counted(budget, cx, |cx| boolean(a, t, op, cx), |d| Some(&d.report))?;
        made.map_or_else(|e| kept(OffsetError::Boolean(e)), |d| Ok(Some(d)))
    };
    let rest = counted(
        budget,
        cx,
        |cx| solid_boolean(made, &low.body, BooleanOp::Subtract, cx),
        |d| Some(&d.report),
    )?;
    let Some(mut rest) = rest.map_or_else(|e| kept(OffsetError::Boolean(e)), |d| Ok(Some(d)))?
    else {
        return Ok(None);
    };
    let Some(besides) = two(&rest.body, &all.body, BooleanOp::Intersect, budget, cx)? else {
        return Ok(None);
    };
    rest.report = on_balance(rest.report);
    let lumps = lumps_of(&besides.body, &mut CapWork { budget, stop })?;
    let mut takes = Vec::new();
    let mut said = (all.report.clone()).then(besides.report.kind());
    let read = each_piece(
        &besides.body,
        &lumps,
        (cx.doc, stop),
        budget,
        |part, budget| {
            let met = two(&part, &ball.body, BooleanOp::Intersect, budget, cx)?;
            if let Some(met) = met
                && lumps_of(&met.body, &mut CapWork { budget, stop })?.is_empty()
            {
                said.extend(debts(met.report.kind()));
            } else {
                takes.push(part);
            }
            Ok(())
        },
    );
    match read {
        Ok(()) => {}
        Err(Unsplit::Step(e)) => return kept(e),
        Err(_) => return Ok(None),
    }
    if takes.len() == lumps.len() {
        return Ok(None);
    }
    said.extend(debts(ball.report));
    Ok(Some(Excused {
        asks: less,
        low,
        rest: rest.kind(),
        takes,
        said,
    }))
}

/// What a step that only decided something leaves unproven: its body is in no result, so what it says of its
/// faces besides is no one's.
fn debts(report: Report<Offset>) -> Report<Offset> {
    let owed = |w: &Warning| {
        matches!(
            w.kind,
            WarningKind::Sampled { .. }
                | WarningKind::Deferred { .. }
                | WarningKind::Decided { .. }
        )
    };
    let mut warnings = report.warnings;
    warnings.retain(owed);
    Report {
        warnings,
        ..Report::empty(0)
    }
}

/// The cavity `made`, less a lump grown with its caps standing, less the pieces `takes` over them. What the
/// steps that told the pieces apart `said` is the cavity's once, however many are taken, and with none
/// too: they let the others stay. The faces they used up are not the cavity's.
fn less_excused(
    mut made: Done<Offset>,
    said: Report<Offset>,
    takes: &[Brep],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, Unsplit> {
    let closed = Vec::new();
    (made.report).extend(Report {
        closed,
        ..on_balance(said)
    });
    for part in takes {
        made = less_on(made, part, budget, cx)?;
    }
    Ok(made)
}

/// The lumps of `body`, each region paid for before it is looked at.
fn lumps_of(body: &Brep, work: &mut CapWork<'_>) -> Result<Vec<RegionId>, OffsetError> {
    let mut lumps = Vec::new();
    for r in body.regions() {
        pay(work, 1)?;
        if r.is_solid() && !r.is_outside() {
            lumps.push(r.id());
        }
    }
    Ok(lumps)
}

/// Gives `see` each of the `lumps` of `body` as a body of its own. [`Brep::part`] goes through all of
/// `body` for each, so that is what each is paid for with, before it is made, with a look at the stop.
fn each_piece(
    body: &Brep,
    lumps: &[RegionId],
    (doc, stop): (&Document, &Stop),
    budget: &mut Budget,
    mut see: impl FnMut(Brep, &mut Budget) -> Result<(), Unsplit>,
) -> Result<(), Unsplit> {
    let all = body.faces().len() + body.edges().len() + body.vertices().len();
    let all = u64::try_from(all).unwrap_or(u64::MAX);
    for &lump in lumps {
        pay(&mut CapWork { budget, stop }, all)?;
        let (part, _) = body.part(&[lump], doc).map_err(parted)?;
        see(part, budget)?;
    }
    Ok(())
}

/// The cavity `made` less the pieces `takes`. What the steps that gave the pieces `said` is the
/// cavity's too then, once however many there are, its work being on the balance (row `PF3482`); the
/// faces they used up are not the cavity's.
fn less_pieces(
    mut made: Done<Offset>,
    said: Report<Offset>,
    takes: &[Brep],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, Unsplit> {
    if takes.is_empty() {
        return Ok(made);
    }
    let closed = Vec::new();
    (made.report).extend(Report {
        closed,
        ..on_balance(said)
    });
    for part in takes {
        made = less_on(made, part, budget, cx)?;
    }
    Ok(made)
}

/// Whether the solid `part` is in the wall `t` behind the flat face `x` (a point `at` and the normal
/// `n`) within `bounds`: `Some(true)` where all of it is, `Some(false)` where none is, to `zone`, and
/// `None` where it is both or is not told. Every height is enclosed ([`reach`]), so where on its own
/// plane or axis a wall is stored changes no answer but to `None`.
fn walled(
    part: &Brep,
    (at, n): (Point3, Vec3),
    bounds: &[Bound],
    (t, zone): (f64, f64),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<bool>, Unsplit> {
    let along = |from: Point3, u: Vec3, budget: &mut Budget| {
        let work = &mut CapWork {
            budget,
            stop: cx.stop,
        };
        let mut all = [f64::INFINITY, f64::NEG_INFINITY];
        for f in part.faces() {
            let Some([lo, hi]) = reach(f, from, u, work)? else {
                return Ok(None);
            };
            all = [all[0].min(lo), all[1].max(hi)];
        }
        Ok::<_, OffsetError>(Some(all))
    };
    let Some([low, high]) = along(at, n, budget)? else {
        return Ok(None);
    };
    if high <= zone - t || low >= -zone {
        return Ok(Some(false));
    }
    let mut within = low >= -t - zone && high <= zone;
    let mut round = Vec::new();
    for bound in bounds {
        match *bound {
            Bound::Flat { at, out, most } => {
                let Some([lo, hi]) = along(at, out, budget)? else {
                    return Ok(None);
                };
                if lo >= most - zone {
                    return Ok(Some(false));
                }
                within &= hi <= most + zone;
            }
            Bound::Round { at: o, z, r } => {
                let Some([lo, hi]) = along(o, z, budget)? else {
                    return Ok(None);
                };
                round.push((o, z, r, lo, hi));
            }
        }
    }
    // perf: a cylinder and at most two Booleans, once for each piece beside a round neighbour.
    for (o, z, r, lo, hi) in round {
        let foot = o + z * (lo - t);
        // The foot as stored is on the axis to far less than the zone, and the tool, with `t` to
        // spare at each end, runs past the piece.
        let beside = off_axis(foot, o, z).hi;
        let under = height(foot, o, z);
        let placed =
            beside <= zone / 1024.0 && under.lo >= lo - 1.5 * t && under.hi <= lo - 0.5 * t;
        let Some(frame) = crate::terms::frame_along(foot, z).filter(|_| placed) else {
            return Ok(None);
        };
        let mm = Length::from_mm;
        let tool = counted(
            budget,
            cx,
            |cx| scx_make::cylinder(&frame, mm(r), mm(hi - lo + 2.0 * t), cx),
            |_| None::<&Report<Offset>>,
        )?
        .map_err(made_of)?;
        let mut has = |op: BooleanOp| {
            let made = counted(
                budget,
                cx,
                |cx| boolean(part, &tool.body, op, cx),
                |d| Some(&d.report),
            );
            let made = made?.map_err(OffsetError::Boolean)?;
            Ok::<_, OffsetError>(made.body.regions().any(scx_brep::Region::is_solid))
        };
        if has(BooleanOp::Subtract)? {
            if !has(BooleanOp::Intersect)? {
                return Ok(Some(false));
            }
            within = false;
        }
    }
    Ok(within.then_some(true))
}

/// A primitive's or a prism's failure that is no refusal of its shape.
fn made_of(e: MakeError) -> OffsetError {
    match (e.kind(), e) {
        (ErrorKind::Cancelled, _) => OffsetError::Stopped,
        (_, MakeError::Full(e)) => OffsetError::Defect(OffsetDefect::Table(e)),
        (ErrorKind::Exhausted, _) => OffsetError::Exhausted,
        (_, e) => OffsetError::Local(LocalError::from(LocalDefect::Make(e))),
    }
}

/// The straight prism `t` high over the flat face `x`, on the side its normal `n` points away from.
/// `None` where its outline makes none, arcs of an ellipse in it read where `ellipses` says so.
fn over_face(
    (x, ellipses): (Face<'_>, bool),
    n: Vec3,
    res: Resolution,
    t: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Made<ExtrudeFaces>>, Unsplit> {
    let Surface::Plane(plane) = x.surface() else {
        return Ok(None);
    };
    let frame = plane.frame();
    let (u, v) = (frame.x().as_vec(), frame.y().as_vec());
    pay_outline(x, budget, cx.stop)?;
    let Some(mut loops) =
        plane_loops_reading(x, frame.origin(), u, v, Some(res.zone().mm()), ellipses)
    else {
        return Ok(None);
    };
    if loops.is_empty() {
        return Ok(None);
    }
    let outer = loops.remove(0);
    let heard = || {
        let work = &mut work_of(budget, cx.stop);
        pay(work, 1)
    };
    let Some(region) = bounded(outer, loops, res, heard)? else {
        return Ok(None);
    };
    // A wall for each side of the outline, and the two caps: its size once more.
    pay_outline(x, budget, cx.stop)?;
    let mm = Length::from_mm;
    let span = if frame.z().as_vec().dot(n) > 0.0 {
        Span::new(mm(-t), mm(0.0))
    } else {
        Span::new(mm(0.0), mm(t))
    };
    let made = counted(
        budget,
        cx,
        |cx| extrude(&region, frame, span, cx),
        |_| None::<&Report<Offset>>,
    )?;
    made.map(Some).or_else(|e| match e.kind() {
        ErrorKind::Refused | ErrorKind::Unsupported => Ok(None),
        _ => Err(made_of(e).into()),
    })
}

/// The region of an outline, `go_on` asked before each part of the look at it, which can take as many as the square of
/// the sides ([`Region::new_until`]). `None` where it bounds none.
///
/// # Errors
///
/// `go_on`'s, as a step's.
fn bounded(
    outer: Vec<scx_planar::Segment>,
    holes: Vec<Vec<scx_planar::Segment>>,
    res: Resolution,
    go_on: impl FnMut() -> Result<(), OffsetError>,
) -> Result<Option<Region>, Unsplit> {
    Ok(Region::new_until(outer, holes, res, go_on)?.ok())
}

/// [`over_face`], an outline without arcs of an ellipse: the straight prism `t` high over the flat face `x`, on the side
/// its normal `n` points away from.
///
/// # Errors
///
/// A defect, a stop and a spent budget.
pub(crate) fn prism_over(
    x: Face<'_>,
    n: Vec3,
    res: Resolution,
    t: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Made<ExtrudeFaces>>, OffsetError> {
    match over_face((x, false), n, res, t, budget, cx) {
        Ok(made) => Ok(made),
        Err(Unsplit::Step(e)) => Err(e),
        Err(_) => Ok(None),
    }
}

/// The open faces of the filled body, told by the body's faces that went into each (module docs,
/// **A side in pieces**).
struct Sides {
    /// The filled body's faces that an open face of the body went into.
    open: BTreeSet<FaceId>,
    /// The open face of the body behind each of those: the first by id where several went into one.
    asked: BTreeMap<FaceId, FaceId>,
    /// The body's closed faces that went into one of those too.
    closed: Vec<FaceId>,
    /// Whether such a closed face may have arcs of an ellipse in its outline, as a cross hole that
    /// leans leaves: for the split of one alone, every other shell is refused as ever.
    ellipses: bool,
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
        let mut asked = BTreeMap::new();
        for &face in opened {
            let kept = filled.faces.kept(face);
            if kept.is_empty() {
                return Err(refused(ShellWhy::OpeningLost { face }));
            }
            for f in kept {
                open.insert(f);
                asked.entry(f).or_insert(face);
            }
        }
        let mut closed = Vec::new();
        if !open.is_empty() {
            closed.extend((body.faces().map(Face::id)).filter(|f| {
                !opened.contains(f)
                    && !gone.contains(f)
                    && filled.faces.kept(*f).iter().any(|k| open.contains(k))
            }));
        }
        Ok(Self {
            open,
            asked,
            closed,
            ellipses: false,
        })
    }

    /// `e`, a refusal of the filled body's shell, naming the body's own opening where it names one.
    fn named(&self, e: OffsetError) -> OffsetError {
        match e {
            OffsetError::Unsupported(OffsetUnsupported::Shell(ShellWhy::OpeningLost { face })) => {
                let face = self.asked.get(&face).copied().unwrap_or(face);
                OffsetError::Unsupported(OffsetUnsupported::Shell(ShellWhy::OpeningLost { face }))
            }
            e => e,
        }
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
            if reach(f, self.at, u, work)?
                .is_some_and(|[lo, hi]| hi <= from + zone || lo >= to - zone)
            {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// A look at the stop, and `units` of the budget.
pub(crate) fn pay(work: &mut CapWork<'_>, units: u64) -> Result<(), OffsetError> {
    work.stop.check().map_err(|_| OffsetError::Stopped)?;
    (work.budget.charge(units)).map_err(|_| OffsetError::Exhausted)
}

/// The control points of a net, none of any other surface.
fn net_of(s: &Surface) -> usize {
    match s {
        Surface::Nurbs(s) => s.points().points().len(),
        _ => 0,
    }
}

/// A reading out of `budget`.
const fn work_of<'a>(budget: &'a mut Budget, stop: &'a Stop) -> CapWork<'a> {
    CapWork { budget, stop }
}

/// `n` as units of a budget.
pub(crate) fn count(n: usize) -> u64 {
    u64::try_from(n).unwrap_or(u64::MAX)
}

/// Whether `lp` runs as an outer loop on `surface` ([`LoopRecord::is_outer`]), paid for the stored size
/// of its trims, a few passes over them, and for every part of a curved one enclosed.
fn runs_outer(
    lp: &LoopRecord,
    surface: &Surface,
    work: &mut CapWork<'_>,
) -> Result<Option<bool>, OffsetError> {
    for u in &lp.uses {
        if let UseGeom::Pcurve { curve, .. } = &u.geom {
            pay(work, count(curve.stored_len()))?;
        }
    }
    lp.is_outer_paid(surface, |units| pay(work, count(units)))
}

/// Pays for the box of `f` in its parameters ([`Face::uv_box`]) and reads it: the same sum whether it was
/// read before or not, and a spent budget or a stop ends it before it is kept
/// ([`Face::read_region_within`]).
pub(crate) fn region_for(f: Face<'_>, work: &mut CapWork<'_>) -> Result<(), OffsetError> {
    (f.read_region_within(work.budget, work.stop))
        .or_else(|e| OffsetError::of_spent(e.kind()).map_or(Ok(()), Err))
}

/// Pays for one reading of the edges and control points of `f`, loop by loop.
pub(crate) fn pay_for(f: Face<'_>, work: &mut CapWork<'_>) -> Result<(), OffsetError> {
    for l in f.loops() {
        pay(work, count(l.uses().len()))?;
    }
    pay(work, count(net_of(f.surface())))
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
            spans.push((u, reach(face, at, u, work)?.ok_or_else(named)?));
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
        let (res, mm) = (self.res, Length::from_mm);
        let made = over_face(
            (self.face, sides.ellipses),
            self.normal,
            res,
            t,
            work.budget,
            cx,
        )?;
        let prism = made.ok_or_else(named)?;
        if (prism.faces.walls.iter().map(Vec::len)).ne(self.feet.iter().map(Vec::len)) {
            return Err(named());
        }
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
        let mut made = counted(
            work.budget,
            cx,
            |cx| offset_body_by(&prism.body, &asks, Join::Extend, cx),
            |d| Some(&d.report),
        )??;
        made.report = on_balance(made.report);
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
                    Some(f) => reach(f, at, u, work)?,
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

/// What the face `f` of the pockets' material came of, by its changes `made`: the filled body's faces
/// ([`Origin::Face`], itself where it kept its id) and the body's ([`Origin::Operand`]). A wall of a
/// pocket and a cap in one plane are one face there, which keeps the cap's id and has no origins:
/// what it took in is in the merges alone.
pub(crate) fn came_of(made: &Changes, f: FaceId) -> impl Iterator<Item = Origin> {
    let faces = &made.faces;
    let origins = faces.origins(f);
    let kept = origins.is_none().then_some(Origin::Face(f));
    let of = origins.into_iter().flat_map(|o| o.iter()).copied();
    let first = faces.merged.partition_point(|m| m.survivor < f);
    let merges = faces.merged.iter().skip(first);
    let taken = merges.take_while(move |m| m.survivor == f).flat_map(|m| {
        let absorbed = m.absorbed.iter().map(|&x| Origin::Face(x));
        absorbed.chain(m.taken.iter().copied())
    });
    kept.into_iter().chain(of).chain(taken)
}

/// [`came_of`] of a face of a lump, told apart.
#[derive(Debug, Default)]
struct Came {
    /// The walls of the body in it, by the body's faces.
    walls: BTreeSet<FaceId>,
    /// The caps in it, by the filled body's faces.
    caps: BTreeSet<FaceId>,
    /// Whether one of those is open.
    open: bool,
}

/// What each face of the lump `b` came of, read once, each record paid for before it is read.
///
/// # Errors
///
/// A stop or an exhausted budget.
fn records(
    b: &Brep,
    made: &Changes,
    opened: &BTreeSet<FaceId>,
    work: &mut CapWork<'_>,
) -> Result<BTreeMap<FaceId, Came>, OffsetError> {
    let mut all = BTreeMap::new();
    for f in b.faces().map(Face::id) {
        let mut came = Came::default();
        let mut of = came_of(made, f);
        loop {
            pay(work, 1)?;
            match of.next() {
                Some(Origin::Operand(_, Entity::Face(x))) => {
                    came.walls.insert(x);
                }
                Some(Origin::Face(x)) => {
                    came.caps.insert(x);
                    came.open |= opened.contains(&x);
                }
                Some(_) => {}
                None => break,
            }
        }
        all.insert(f, came);
    }
    Ok(all)
}

/// The caps of the lump `b` that stay where they are while its other faces move out by the wall
/// (module docs, **Caps**): each flat face that came of the filled body, by the lump's records `came`,
/// and that no pocket wall leans past. The cap of an open face stays only where it may be a step, the
/// lump running on past its plane, and no other face is open: `several` says whether one is.
///
/// # Errors
///
/// A stop or an exhausted budget.
fn resting(
    b: &Brep,
    came: &BTreeMap<FaceId, Came>,
    several: bool,
    out: Length,
    work: &mut CapWork<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let zone = b.resolution().zone().mm();
    let own = |f: FaceId| came.get(&f).is_some_and(|c| !c.walls.is_empty());
    let open = |f: FaceId| came.get(&f).is_some_and(|c| c.open);
    let mut walls = Walls::new(b, own, open);
    let mut stay = BTreeSet::new();
    for (&f, _) in came.iter().filter(|(_, c)| !c.caps.is_empty()) {
        pay(work, 1)?;
        let Some((cap, plane)) = b.face(f).and_then(|c| Some((c, outward_plane(c)?))) else {
            continue;
        };
        // An open face's cap: only a step's, the one open face there is.
        if open(cap.id()) {
            if several {
                continue;
            }
            // whether a face may run past the plane: an upper bound, no proof of a step
            let mut past = false;
            for w in b.faces() {
                pay(work, 1)?;
                past =
                    own(w.id()) && reach(w, plane.0, plane.1, work)?.is_some_and(|[_, m]| m > zone);
                if past {
                    break;
                }
            }
            if !past {
                continue;
            }
        }
        if walls.let_stay(plane, out.mm(), work)? {
            stay.insert(cap.id());
        }
    }
    Ok(stay)
}

/// What bounds the space behind a flat face that its wall may take, sideways.
enum Bound {
    /// No further than `most` along `out` from `at`.
    Flat { at: Point3, out: Vec3, most: f64 },
    /// Within `r` of the axis through `at` along `z`.
    Round { at: Point3, z: Vec3, r: f64 },
}

/// The [`Bound`]s of the wall `t` behind the closed flat face `x` of `body`, one for each edge: the
/// face beside it, moved by the wall into the body where the edge is concave and the face closed, for
/// the two walls run on to each other there. So a point behind `x` and within all of them is in the
/// sharp wall. `None` where that is not read: `x` has a hole, is not convex, or has a neighbour that
/// is no plane and no cylinder about it square to it, or two such.
///
/// # Errors
///
/// A stop, an exhausted budget or a defect of the reading.
fn bounds(
    body: &Brep,
    x: Face<'_>,
    n: Vec3,
    opened: &BTreeSet<FaceId>,
    t: f64,
    work: &mut CapWork<'_>,
) -> Result<Option<Vec<Bound>>, OffsetError> {
    let zone = body.resolution().zone().mm();
    let mut loops = x.loops();
    let (Some(outline), None) = (loops.next(), loops.next()) else {
        return Ok(None);
    };
    let mut found = Vec::new();
    let mut about: Option<(Point3, f64)> = None;
    for edge in outline.uses().map(scx_brep::Use::edge) {
        pay(work, 1)?;
        let mut others = edge.fins().map(|f| f.face).filter(|&f| f != x.id());
        let (Some(other), None) = (others.next(), others.next()) else {
            return Ok(None);
        };
        let Some(beside) = body.face(other) else {
            return Ok(None);
        };
        let turn = match convex_along(body, edge.id(), EFF_ZERO_RAD, work.budget, work.stop) {
            Ok(turn) => turn,
            Err(BodyqError::Refused(_) | BodyqError::Unsupported(_)) => return Ok(None),
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Err(e) => {
                return Err(OffsetError::Local(LocalError::Defect(LocalDefect::Query(
                    e,
                ))));
            }
        };
        // away from `x`: with the neighbour's normal over an edge of the body, against it in a corner
        let (away, most) = match turn {
            ConvexAlong::Convex => (1.0, 0.0),
            ConvexAlong::Concave if opened.contains(&other) => (-1.0, 0.0),
            ConvexAlong::Concave => (-1.0, t),
            _ => return Ok(None),
        };
        let at = edge.start().point();
        if let Some((_, m)) = outward_plane(beside) {
            let out = m * away;
            let within = reach(x, at, out, work)?.is_some_and(|[_, most]| most <= zone);
            if !within {
                return Ok(None);
            }
            found.push(Bound::Flat { at, out, most });
        } else if let Surface::Cylinder(c) = beside.surface() {
            let (o, z, r) = (c.frame().origin(), c.frame().z().as_vec(), c.radius().mm());
            let off = |p: Point3| off_axis(p, o, z).hi;
            let square = z.cross(n).length() <= EFF_ZERO_RAD;
            let one = about.is_none_or(|(q, s)| off(q) <= zone && (s - r).abs() <= zone);
            let mut inside = true;
            for u in outline.uses() {
                pay(work, 1)?;
                inside &= off(u.edge().start().point()) <= r + zone;
                inside &= off(u.edge().end().point()) <= r + zone;
            }
            // which side of the arc `x` is on: a wall of the body beside it has it inside, and a
            // pocket's wall too, so the neighbour's normal is from the axis in the one case only
            let from = turned_out(beside, o, z);
            if !square || !one || !inside || from != Some(away > 0.0) {
                return Ok(None);
            }
            about = Some((o, r));
            let r = r + most;
            found.push(Bound::Round { at: o, z, r });
        } else {
            return Ok(None);
        }
    }
    Ok(Some(found))
}

/// Whether the normal of the cylindrical `face` about the axis through `o` along `z`, out of the
/// material, points away from the axis. `None` where rounding leaves that open.
fn turned_out(face: Face<'_>, o: Point3, z: Vec3) -> Option<bool> {
    let (p, m) = crate::regions::outward(face)?;
    let (d, z, m) = (
        p.map(Ivl::from) - o.map(Ivl::from),
        z.map(Ivl::from),
        m.map(Ivl::from),
    );
    let out = d.dot(m) - d.dot(z) * z.dot(m) / z.dot(z);
    (out.lo > 0.0 || out.hi < 0.0).then_some(out.lo > 0.0)
}

/// An enclosure of the length of `v`.
fn size(v: Vec3<Ivl>) -> Ivl {
    (v.x.square() + v.y.square() + v.z.square()).sqrt()
}

/// An enclosure of how far `p` is from the axis through `o` along `z`.
fn off_axis(p: Point3, o: Point3, z: Vec3) -> Ivl {
    let z = z.map(Ivl::from);
    size((p.map(Ivl::from) - o.map(Ivl::from)).cross(z)) / size(z)
}

/// An enclosure of the height of `p` over the plane through `from` square to `u`, as those are
/// stored. The differences, the products and the sum of the three products are kept with their
/// rounding errors, so a `from` far off along the plane costs nothing: what cancels does so exactly.
fn height(p: Point3, from: Point3, u: Vec3) -> Ivl {
    // more than the errors two products below the normal range can lose
    const LOST: f64 = 1e-290;
    let mut rest = Ivl::new(-LOST, LOST);
    let mut sum = 0.0;
    for (p, o, u) in [(p.x, from.x, u.x), (p.y, from.y, u.y), (p.z, from.z, u.z)] {
        let (d, d_off) = two_sum(p, -o);
        let (part, part_off) = two_prod(d, u);
        let (next, sum_off) = two_sum(sum, part);
        sum = next;
        rest = rest + Ivl::from(d_off) * Ivl::from(u) + part_off.into() + sum_off.into();
    }
    (Ivl::from(sum) + rest) / size(u.map(Ivl::from))
}

/// Bounds on the [`height`] of every point of `f`, rounded outward. `None` where the face is of a kind not read,
/// or a height is not finite. Paid for by the edges and control points it reads, and on a net by what the trim
/// takes that tells the part of it the face is on: its curves may hold far more points than the net.
fn reach(
    f: Face<'_>,
    from: Point3,
    u: Vec3,
    work: &mut CapWork<'_>,
) -> Result<Option<[f64; 2]>, OffsetError> {
    pay_for(f, work)?;
    let mut read = true;
    let cover = f.net_cover_past_within(|n| pay(work, n))?;
    let found = extent_by(f, cover, u, true, |p| {
        let h = height(p, from, u);
        read &= h.is_finite();
        let mid = h.mid();
        (mid, round_up((h.hi - mid).max(mid - h.lo)))
    });
    let found = found.map(|(lo, hi)| [round_down(lo), round_up(hi)]);
    Ok(found.filter(|[lo, hi]| read && lo.is_finite() && hi.is_finite()))
}

/// An open face of the filled body with the edges a cap may grow past, under it.
struct Mouth {
    /// The body's own open face behind it ([`Sides::asked`]).
    face: FaceId,
    on: Surface,
    /// The face across each edge not proved convex or smooth all along, and the edge's box, where
    /// it has one.
    past: Vec<(FaceId, Option<Extent3d>)>,
}

/// The [`Mouth`]s of the filled body `a`. An edge whose turn is not read, or not decided, counts as
/// one a cap may grow past.
///
/// # Errors
///
/// A stop, an exhausted budget or a defect of the reading.
fn mouths(a: &Brep, sides: &Sides, work: &mut CapWork<'_>) -> Result<Vec<Mouth>, OffsetError> {
    let mut found = Vec::new();
    for (&open, &face) in &sides.asked {
        let Some(open) = a.face(open) else {
            continue;
        };
        let mut past = Vec::new();
        for edge in open.uses().map(scx_brep::Use::edge) {
            pay(work, 1)?;
            match convex_along(a, edge.id(), EFF_ZERO_RAD, work.budget, work.stop) {
                Ok(ConvexAlong::Convex | ConvexAlong::Tangent) => continue,
                Ok(_) | Err(BodyqError::Refused(_) | BodyqError::Unsupported(_)) => {}
                Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
                Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
                Err(e) => {
                    return Err(OffsetError::Local(LocalError::Defect(LocalDefect::Query(
                        e,
                    ))));
                }
            }
            let across = edge.fins().map(|x| x.face).filter(|&f| f != open.id());
            past.extend(across.map(|f| (f, edge.bounding_box())));
        }
        if !past.is_empty() {
            let on = open.surface().clone();
            found.push(Mouth { face, on, past });
        }
    }
    Ok(found)
}

/// The body's opening that a moved cap of a lump may grow under (module docs, **Caps**): that of
/// one of the `mouths` with an edge whose far side the cap is of and whose box meets that of the
/// lump grown, where a wall of the lump's own lies on the open face's surface. The lump is given
/// with its faces that move and its grown body; `came` are its records.
///
/// # Errors
///
/// A stop or an exhausted budget: every cap, edge and wall looked at is paid for.
fn under_opening(
    mouths: &[Mouth],
    came: &BTreeMap<FaceId, Came>,
    (b, asks, grown): (&Brep, &[(FaceId, Length)], &Brep),
    work: &mut CapWork<'_>,
) -> Result<Option<FaceId>, OffsetError> {
    if mouths.is_empty() {
        return Ok(None);
    }
    // The filled body's faces that the moved caps are of.
    let mut moved = BTreeSet::new();
    for &(f, _) in asks {
        let of = came.get(&f).map(|c| &c.caps);
        pay(work, 1 + of.map_or(0, |c| c.len() as u64))?;
        moved.extend(of.into_iter().flatten().copied());
    }
    let zone = grown.resolution().zone().mm();
    let reach = grown.bounding_box();
    let mut beside = Vec::new();
    for mouth in mouths {
        for (side, at) in &mouth.past {
            pay(work, 1)?;
            let apart = matches!((&reach, at), (Some(r), Some(e)) if r.are_disjoint(e, zone));
            if !apart && moved.contains(side) {
                beside.push(mouth);
                break;
            }
        }
    }
    if beside.is_empty() {
        return Ok(None);
    }
    let mut walls = Vec::new();
    for f in b.faces() {
        pay(work, 1)?;
        let own = came.get(&f.id()).is_some_and(|c| !c.walls.is_empty());
        if own && let Some(over) = f.bounding_box() {
            walls.push((f.surface(), over));
        }
    }
    on_one_surface(&beside, &walls, b.resolution(), work)
}

/// The opening of the first of `beside` that one of `walls`, surfaces with their faces' boxes, lies
/// on one surface with. Each pair is paid for, by the wall's control points too.
fn on_one_surface(
    beside: &[&Mouth],
    walls: &[(&Surface, Extent3d)],
    res: Resolution,
    work: &mut CapWork<'_>,
) -> Result<Option<FaceId>, OffsetError> {
    for mouth in beside {
        for (wall, over) in walls {
            pay(
                work,
                1 + u64::try_from(net_of(wall)).unwrap_or(u64::MAX - 1),
            )?;
            if same_surface(wall, &mouth.on, over, res) {
                return Ok(Some(mouth.face));
            }
        }
    }
    Ok(None)
}

/// A lump that could not be taken out of the pockets' material: a defect, as the lump is the
/// material's own.
pub(crate) fn parted(e: PartError) -> OffsetError {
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
    /// `face` as a bore; `None` where it is no hollow round or has no box. Its box is paid for.
    fn of(face: Face<'_>, work: &mut CapWork<'_>) -> Result<Option<Self>, OffsetError> {
        if !hollow_round(face) {
            return Ok(None);
        }
        Self::along(face, work)
    }

    /// The cylinder `face` read so, whichever side its material is on.
    fn along(face: Face<'_>, work: &mut CapWork<'_>) -> Result<Option<Self>, OffsetError> {
        let Surface::Cylinder(c) = face.surface() else {
            return Ok(None);
        };
        region_for(face, work)?;
        // A cylinder's second parameter is the height along its axis, millimetres.
        Ok(face.uv_box().map(|over| Self {
            face: face.id(),
            axis: (c.frame().origin(), c.frame().z().as_vec()),
            radius: c.radius().mm(),
            span: (over.min().y, over.max().y),
        }))
    }

    /// Whether this hole, in `side` from wall to wall, touches it or comes out of it once the hole is
    /// grown and the side moved in by `wall`, at a place both faces reach (module docs, **Cross holes**).
    /// Axes within the angular zero of parallel give `false`.
    fn comes_out(&self, side: &Self, wall: f64, zone: f64) -> bool {
        let Some((p, q)) = nearest(self, side, 0.0) else {
            return false;
        };
        // Where a face ends before the axes are nearest, the two points are not square to both.
        let apart = q - p;
        if apart.dot(self.axis.1).abs() > zone || apart.dot(side.axis.1).abs() > zone {
            return false;
        }
        let far = apart.length() + self.radius;
        far < side.radius && far + wall > side.radius - wall - zone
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
/// ([`Limit::slack`]); `None` proves nothing. Each move pays for a look at every limit.
fn witness(
    limits: &[Limit],
    mut p: Point3,
    margin: f64,
    work: &mut CapWork<'_>,
) -> Result<Option<Point3>, OffsetError> {
    for _ in 0..WITNESS_MOVES {
        pay(work, count(limits.len()))?;
        let least = limits
            .iter()
            .map(|l| (l, l.slack(p)))
            .min_by(|a, b| a.1.total_cmp(&b.1));
        let Some((least, slack)) = least else {
            return Ok(None);
        };
        if slack > margin {
            return Ok(Some(p));
        }
        let Some(to) = least.inward(p, 2.0 * margin - slack) else {
            return Ok(None);
        };
        p = to;
    }
    Ok(None)
}

/// The pockets of `body` where the split is the route of its inward shell for how it touches itself (row
/// `PF12294`): it does along an edge, and at every such edge stands the wall of a pocket none of whose
/// faces is open. Two holes that touch, or a hole and the outside, share their line, so grown by any wall
/// their materials overlap there. That is read from the body, before any offset: the offset face by face
/// has one edge there for walls that part. It is the reason to take the split, no proof that it closes.
///
/// A look at the edges for a body that touches itself along none; for the rest its pockets' reading,
/// which is handed on. All of it out of `look`.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn touching(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    look: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Pockets>, OffsetError> {
    if t >= 0.0 {
        return Ok(None);
    }
    let parted = scx_local::touches_apart(body, look, cx).map_err(OffsetError::of_read)?;
    let Some((apart, _)) = parted else {
        return Ok(None);
    };
    cx.trace.event(Event::Phase("touching shell: parted"));
    let read = Pockets::on_copy(apart, &BTreeSet::new(), look, cx)?;
    cx.trace.event(Event::Phase("touching shell: pockets"));
    let mut walls: BTreeSet<FaceId> = BTreeSet::new();
    for p in read.found.iter().flatten() {
        pay(&mut work_of(look, cx.stop), count(p.faces.len()))?;
        if p.faces.iter().all(|f| !opened.contains(f)) {
            walls.extend(p.faces.iter().copied());
        }
    }
    let touches = scx_local::touching_edges(body, look, cx.stop).map_err(OffsetError::of_read)?;
    for e in touches.into_iter().filter_map(|e| body.edge(e)) {
        pay(&mut work_of(look, cx.stop), count(e.fins().len()))?;
        if !e.fins().any(|f| walls.contains(&f.face)) {
            return Ok(None);
        }
    }
    Ok(Some(read))
}

/// How many faces a scan that is paid for goes over between two looks at the stop.
const POLLED: usize = 64;

/// Holes across a round side whose moved walls meet the moved side in curves of another kind (module
/// docs, **Cross holes**).
pub(crate) struct CrossHoles {
    /// Those holes' faces.
    holes: BTreeSet<FaceId>,
    /// Every pocket of the body with no open face, theirs among them.
    pieces: Vec<Feature>,
}

impl CrossHoles {
    /// Reads them off `body`, for an inward wall `t < 0`; `None` where there is none, or one is no
    /// pocket: its shell goes the way it goes without this. All of it out of `look`.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
    pub(crate) fn of(
        body: &Brep,
        opened: &BTreeSet<FaceId>,
        t: f64,
        look: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Self>, OffsetError> {
        if t >= 0.0 {
            return Ok(None);
        }
        let zone = body.resolution().zone().mm();
        let work = &mut work_of(look, cx.stop);
        pay(work, count(body.face_slots()))?;
        let mut holes = BTreeSet::new();
        // The round sides read so far, `None` for a face that is none.
        let mut sides: BTreeMap<FaceId, Option<Bore>> = BTreeMap::new();
        for (i, f) in body.faces().enumerate() {
            // The places are paid for: a look at the stop for a block of them.
            if i % POLLED == 0 {
                pay(work, 0)?;
            }
            if opened.contains(&f.id()) || !hollow_round(f) {
                continue;
            }
            pay_for(f, work)?;
            let Some(bore) = Bore::of(f, work)? else {
                continue;
            };
            for u in f.uses() {
                let e = u.edge();
                pay(work, count(e.fins().len()))?;
                for x in e.fins().filter(|x| !opened.contains(&x.face)) {
                    let side = match sides.entry(x.face) {
                        Entry::Occupied(read) => read.into_mut(),
                        Entry::Vacant(slot) => {
                            slot.insert(match body.face(x.face).filter(|&s| full_round(s)) {
                                Some(side) => Bore::along(side, work)?,
                                None => None,
                            })
                        }
                    };
                    if (side.as_ref()).is_some_and(|s| bore.comes_out(s, -t, zone)) {
                        holes.insert(f.id());
                    }
                }
            }
        }
        if holes.is_empty() {
            return Ok(None);
        }
        let Some(found) = Pockets::of(body, &holes, look, cx)?.found else {
            return Ok(None);
        };
        let work = &mut work_of(look, cx.stop);
        for p in &found {
            pay(work, count(p.faces.len()))?;
        }
        let pieces: Vec<Feature> = (found.into_iter())
            .filter(|p| p.faces.iter().all(|f| !opened.contains(f)))
            .collect();
        // Each face of them once, paid above, and each hole's once.
        pay(work, count(holes.len()))?;
        let taken: BTreeSet<FaceId> = pieces.iter().flat_map(|p| &p.faces).copied().collect();
        Ok((holes.is_subset(&taken)).then_some(Self { holes, pieces }))
    }

    /// The cavity of the body they were read from, those pockets split off.
    ///
    /// # Errors
    ///
    /// As [`cavity_less`]: what a step refuses is the shell's refusal.
    pub(crate) fn cavity(
        self,
        body: &Brep,
        opened: &BTreeSet<FaceId>,
        thickness: Length,
        look: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Offset>, OffsetError> {
        let (on, join, by) = ((body, None), Join::Extend, Chosen::Cross(&self.holes));
        split(on, opened, thickness, join, self.pieces, by, look, cx).map_err(chosen)
    }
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
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]: all of it comes out of `look`.
pub(crate) fn bores_meet(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    look: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    // The pairs near enough, from the faces alone, before any edge's convexity is read: most
    // bodies stop here.
    if t >= 0.0 {
        return Ok(false);
    }
    let wall = -t;
    let work = &mut work_of(look, cx.stop);
    pay(work, count(body.face_slots()))?;
    let mut bores: Vec<Bore> = Vec::new();
    for (i, f) in body.faces().enumerate() {
        if i % POLLED == 0 {
            pay(work, 0)?;
        }
        if !opened.contains(&f.id()) {
            bores.extend(Bore::of(f, work)?);
        }
    }
    near_bores_meet(body, opened, &mut NearBores::of(&bores, wall), look, cx)
}

/// The pairs of `bores` whose axes pass nearer than their radii grown by `wall`, in order, each
/// looked for when it is asked for: none is kept.
struct NearBores<'a> {
    bores: &'a [Bore],
    wall: f64,
    /// The places of the pair to compare next, the first before the second.
    at: (usize, usize),
}

impl<'a> NearBores<'a> {
    const fn of(bores: &'a [Bore], wall: f64) -> Self {
        let at = (0, 1);
        Self { bores, wall, at }
    }

    /// The next pair near enough, with the point that shares the gap between the two axes out as
    /// the grown radii do. Each comparison is paid for, and the stop looked at, before it is made.
    fn next(
        &mut self,
        work: &mut CapWork<'_>,
    ) -> Result<Option<(&'a Bore, &'a Bore, Point3)>, OffsetError> {
        while let Some(a) = self.bores.get(self.at.0) {
            let Some(b) = self.bores.get(self.at.1) else {
                self.at = (self.at.0 + 1, self.at.0 + 2);
                continue;
            };
            pay(work, 1)?;
            self.at.1 += 1;
            let Some((p, q)) = nearest(a, b, self.wall) else {
                continue;
            };
            let (ra, rb) = (a.radius + self.wall, b.radius + self.wall);
            if (q - p).length() < ra + rb {
                return Ok(Some((a, b, p + (q - p) * (ra / (ra + rb)))));
            }
        }
        Ok(None)
    }
}

/// [`bores_meet`] of the body `near` was read from. The pockets are read once, at the first pair near
/// enough, and the pairs after it are looked for only until one is proved to overlap.
fn near_bores_meet(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    near: &mut NearBores<'_>,
    look: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    let (bores, wall) = (near.bores, near.wall);
    let zone = body.resolution().zone().mm();
    let Some(first) = near.next(&mut work_of(look, cx.stop))? else {
        return Ok(false);
    };
    let Some(found) = pockets(body, look, cx)? else {
        return Ok(false);
    };
    let work = &mut work_of(look, cx.stop);
    // Each bore is looked for in every feature, and then every feature gone over once more.
    let held: usize = found.iter().map(|f| f.faces.len()).sum();
    for _ in 0..=bores.len() {
        pay(work, count(held))?;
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
    pay(work, count(body.face_slots()))?;
    let Some(inset) = body
        .faces()
        .filter(|f| !of_bores.contains(&f.id()))
        .map(|f| Limit::inset(f, wall))
        .collect::<Option<Vec<Limit>>>()
    else {
        return Ok(false);
    };
    let mut overlap = false;
    let mut pair = Some(first);
    while let Some((a, b, start)) = pair {
        pay(work, 1)?;
        if let (Some(of_a), Some(of_b)) = (plain.get(&a.face), plain.get(&b.face)) {
            pay(work, count(inset.len()))?;
            let limits = [inset.as_slice(), of_a, of_b].concat();
            if witness(&limits, start, zone, work)?.is_some() {
                overlap = true;
                break;
            }
        }
        pair = near.next(work)?;
    }
    if !overlap {
        return Ok(false);
    }
    // Its walks over the faces and the edges; the convexity of each edge it pays for itself.
    pay(work, count(body.face_slots() + body.edge_slots()))?;
    convex_without(body, &of_bores, look, cx.stop)
}

/// The cavity of `body`'s inward shell by the wall `thickness` (negative), open through `opened`,
/// where a thread in it is a pocket whose turns run into each other once the faces have moved
/// (row `PF10713`): read from the thread's sweeps before any offset (`crate::thread_bands`), the
/// split is then the shell's only route. The thread's pocket must come off, and its filling is
/// read again for its own bands; other pockets are split off as in any split. `None` for any
/// other body, a thread that is no pocket or whose bands are not proved too: its shell goes the
/// way it goes without this.
///
/// # Errors
///
/// As [`cavity_less`]: what a step refuses is the shell's refusal, by its own name, to be handed on
/// by every caller; [`ShellWhy::ThreadTurnsMeet`] where that thread's filling was not taken off in
/// bands; the budget `look`, which every reading here comes out of, a miss's too, for the caller to
/// report.
pub(crate) fn cavity_in_bands(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    look: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    match banded_pocket(body, opened, thickness, look, cx)? {
        Some(pocket) => (pocket.cavity(body, opened, thickness, look, cx)).map(Some),
        None => Ok(None),
    }
}

/// The pocket of a body whose thread's turns run into each other ([`cavity_in_bands`]).
pub(crate) struct BandedPocket {
    /// The thread's two flanks.
    flanks: [FaceId; 2],
    /// Every pocket of the body with no open face, that one among them.
    pieces: Vec<Feature>,
}

impl BandedPocket {
    /// [`cavity_in_bands`] of the body it was read from.
    ///
    /// # Errors
    ///
    /// Said there.
    pub(crate) fn cavity(
        self,
        body: &Brep,
        opened: &BTreeSet<FaceId>,
        thickness: Length,
        look: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Offset>, OffsetError> {
        let (pieces, chosen_for) = (self.pieces, Chosen::Thread(self.flanks));
        let join = Join::Extend;
        let on = (body, None);
        split(on, opened, thickness, join, pieces, chosen_for, look, cx).map_err(chosen)
    }

    /// The refusal where the thread chosen here is not taken off in bands after all.
    pub(crate) const fn lost(&self) -> OffsetError {
        let [face, _] = self.flanks;
        OffsetError::Unsupported(OffsetUnsupported::Shell(ShellWhy::ThreadTurnsMeet { face }))
    }
}

/// The reading of [`cavity_in_bands`], before anything is made.
///
/// # Errors
///
/// The stop, and the budget `look` of the reading.
pub(crate) fn banded_pocket(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    look: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<BandedPocket>, OffsetError> {
    let t = thickness.mm();
    if t >= 0.0 {
        return Ok(None);
    }
    let moved = |f| if opened.contains(&f) { 0.0 } else { t };
    let work = &mut Work {
        budget: look,
        stop: cx.stop,
    };
    let Some(Turns::Meet { flanks, .. }) = turns(body, Groove::Space, moved, work)? else {
        return Ok(None);
    };
    let found = pockets(body, look, cx)?;
    let work = &mut work_of(look, cx.stop);
    for p in found.iter().flatten() {
        pay(work, count(p.faces.len()))?;
    }
    let pieces: Vec<Feature> = (found.into_iter().flatten())
        .filter(|p| p.faces.iter().all(|f| !opened.contains(f)))
        .collect();
    let threaded = |p: &Feature| flanks.iter().all(|f| p.faces.contains(f));
    Ok((pieces.iter().any(threaded)).then_some(BandedPocket { flanks, pieces }))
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
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]: all of it comes out of `look`.
pub(crate) fn breaks_out(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    look: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    if t >= 0.0 {
        return Ok(false);
    }
    let (wall, zone) = (-t, body.resolution().zone().mm());
    let mut found: Option<Vec<Feature>> = None;
    for bore in body.faces().filter(|f| !opened.contains(&f.id())) {
        let work = &mut work_of(look, cx.stop);
        pay(work, 1)?;
        let Some(b) = Bore::of(bore, work)? else {
            continue;
        };
        for u in bore.uses() {
            pay(work, 1 + count(u.edge().fins().len()))?;
        }
        let beside: BTreeSet<FaceId> = bore
            .uses()
            .flat_map(|u| u.edge().fins().map(|n| n.face))
            .chain([b.face])
            .collect();
        for face in body
            .faces()
            .filter(|f| !opened.contains(&f.id()) && !beside.contains(&f.id()))
        {
            let work = &mut work_of(look, cx.stop);
            pay(work, 1)?;
            let reach = b.radius + wall - zone;
            let Some(p) = sunk_within(body, face, &b, wall, reach, work)? else {
                continue;
            };
            if found.is_none() {
                found = Some(pockets(body, look, cx)?.unwrap_or_default());
            }
            let features = found.as_deref().unwrap_or_default();
            // the features' faces, for the one with the bore, and the body's for an open one of it
            let work = &mut work_of(look, cx.stop);
            pay(work, count(body.face_slots()))?;
            for f in features {
                pay(work, count(f.faces.len()))?;
            }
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
/// ([`breaks_out`]); `None` where none is found. Its trim is paid for before it is read, and each point
/// tried before it is.
fn sunk_within(
    body: &Brep,
    face: Face<'_>,
    bore: &Bore,
    wall: f64,
    reach: f64,
    work: &mut CapWork<'_>,
) -> Result<Option<Point3>, OffsetError> {
    pay_for(face, work)?;
    region_for(face, work)?;
    if let Err(e) = face.uv_enclosure_within(work.budget, work.stop) {
        return OffsetError::of_spent(e.kind()).map_or(Ok(None), Err);
    }
    let Ok(read) = scx_bodyq::trimmed_face(body, face.id()) else {
        return Ok(None);
    };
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
    let inside = |uv: Point2, work: &mut CapWork<'_>| -> Result<bool, OffsetError> {
        pay(work, 1)?;
        let side = face.contains_uv_by(uv, |n| pay(work, n))?;
        Ok(side == Some(UvSide::Inside))
    };
    let step = |i: u8| (f64::from(i) + 0.5) / f64::from(ACROSS);
    let mut best: Option<((f64, Point3), Point2)> = None;
    for (i, j) in (0..ACROSS).flat_map(|i| (0..ACROSS).map(move |j| (i, j))) {
        let uv = Point2::new(lo.x + size.x * step(i), lo.y + size.y * step(j));
        if !inside(uv, work)? {
            continue;
        }
        // the first of equals, as `min_by` takes
        if let Some(e) = off(uv)
            && best.is_none_or(|(b, _)| e.0.total_cmp(&b.0).is_lt())
        {
            best = Some((e, uv));
        }
    }
    let Some(((mut d, mut p), mut uv)) = best else {
        return Ok(None);
    };
    let mut h = 0.5 / f64::from(ACROSS);
    for _ in 0..HALVINGS {
        if d < reach {
            return Ok(Some(p));
        }
        for (x, y) in [(h, 0.0), (-h, 0.0), (0.0, h), (0.0, -h)] {
            let to = Point2::new(uv.x + size.x * x, uv.y + size.y * y);
            pay(work, 1)?;
            if let Some(e) = off(to).filter(|e| e.0 < d)
                && inside(to, work)?
            {
                ((d, p), uv) = (e, to);
            }
        }
        h *= 0.5;
    }
    Ok((d < reach).then_some(p))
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
    stop: &Stop,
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
mod bands;

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::f64::consts::PI;
    use std::slice;

    use scx_boolean::BooleanError;
    use scx_brep::op::{NoTrace, PlainCx, Proofs, Scratch, Settings};
    use scx_curve::{Circle, Curve, Curve2};
    use scx_mass::{RelAccuracy, volume};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_planar::Segment;
    use scx_surface::Plane;

    use super::*;
    use crate::between::tests::{Told, long_trim};
    use crate::consumed::extent_from;
    use crate::error::OffsetDefect;

    /// A round plate with `n` slots cut askew, so that the boxes of any two overlap: its outline.
    fn askew_slots(n: u32) -> (Vec<Segment>, Vec<Vec<Segment>>) {
        let at = Point2::new;
        let rim = Segment::circle_seamed_at(at(0.0, 0.0), 5.0, at(5.0, 0.0), Sense::Forward);
        let slot = |i: u32| {
            let low = f64::from(2 * i) / f64::from(n) - 1.0;
            let corner = |x: f64, y: f64| at(x - y, x + y);
            let ring = [
                corner(-1.0, low),
                corner(1.0, low),
                corner(1.0, low + 0.002),
                corner(-1.0, low + 0.002),
            ];
            (ring.iter().zip(ring.iter().cycle().skip(1)))
                .map(|(&a, &b)| Segment::line(a, b))
                .collect()
        };
        (vec![rim.unwrap()], (0..n).map(slot).collect())
    }

    /// The look at an outline takes as many parts as the square of its sides where their boxes overlap. The prism over
    /// it pays for each, and a grant that ends in them, or a stop, is told as such.
    #[test]
    fn a_prism_over_many_slots_is_paid_for_and_hears_a_stop() {
        let res = Document::default().resolution();
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        for n in [4_u32, 16, 64] {
            let (outer, holes) = askew_slots(n);
            let mut looks = 0_u64;
            let counted = bounded(outer.clone(), holes.clone(), res, || {
                looks += 1;
                Ok(())
            });
            let region = counted.ok().flatten().unwrap();
            let sides = u64::from(4 * n + 1);
            assert!(looks > sides, "{n}: {looks}");
            let mut plain = PlainCx::new();
            let doc = Document::default();
            let span = Span::new(mm(-3.0), mm(0.0));
            let body = extrude(&region, &at, span, &mut plain.cx(&doc)).unwrap();
            let end = body.body.face(body.faces.end).unwrap();
            let prism = |budget: &mut Budget, stop: &Stop| {
                let (settings, mut scratch) = (Settings::new(), Scratch::new());
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                prism_over(end, Vec3::Z, res, 2.0, budget, cx)
            };
            let mut all = Budget::unlimited();
            let made = prism(&mut all, &Stop::new()).unwrap().unwrap();
            assert_eq!(made.body.faces().count(), 4 * n as usize + 3);
            // the outline read, looked at and drawn up
            let whole = all.used();
            assert_eq!(whole, looks + 2 * sides, "{n}");
            assert!(prism(&mut Budget::new(whole), &Stop::new()).is_ok());
            for short in [
                0,
                sides,
                2 * sides + 1,
                sides + looks / 2,
                sides + looks - 1,
                whole - 1,
            ] {
                let got = prism(&mut Budget::new(short), &Stop::new()).map(|_| ());
                assert!(
                    matches!(got, Err(OffsetError::Exhausted)),
                    "{n}, {short}: {got:?}"
                );
            }
            // the stop comes among the pairs of sides
            let stop = Stop::new();
            let (mut asked, set_at) = (0_u64, sides + (looks - sides) / 2);
            let got = bounded(outer, holes, res, || {
                asked += 1;
                if asked == set_at {
                    stop.set();
                }
                stop.check().map_err(|_| OffsetError::Stopped)
            });
            assert!(matches!(got, Err(Unsplit::Step(OffsetError::Stopped))));
            assert_eq!(asked, set_at);
            let got = prism(&mut Budget::unlimited(), &stop).map(|_| ());
            assert!(matches!(got, Err(OffsetError::Stopped)), "{got:?}");
        }
    }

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

    /// Rows PF6814 and PF13495: a round on a net is hollow beside the flat it is tangent to where its
    /// control points lie on the open side, and not where they lie behind it. Its points are paid for
    /// first: one unit short of what the answer takes, and a stop, come out as themselves.
    #[test]
    fn a_round_on_a_net_is_hollow_on_the_open_side_of_its_flat() {
        let p = Point2::new;
        let prism = |cut: Vec<Segment>, cx: &mut Cx<'_>| {
            let mut outline = vec![
                Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
                Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
            ];
            outline.extend(cut);
            let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
            let span = Span::new(mm(0.0), mm(5.0));
            let body = extrude(&region, &Frame::WORLD, span, cx).unwrap().body;
            let all: Vec<FaceId> = body.faces().map(Face::id).collect();
            scx_bodyq::nurbs_twin_of(&body, &all).unwrap().body
        };
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let about = p(3.0, 3.0);
        let notch = prism(
            vec![
                Segment::line(p(4.0, 0.0), p(4.0, 2.0)),
                Segment::line(p(4.0, 2.0), p(3.0, 2.0)),
                Segment::arc(about, p(3.0, 2.0), p(2.0, 3.0), Sense::Reversed),
                Segment::line(p(2.0, 3.0), p(2.0, 4.0)),
                Segment::line(p(2.0, 4.0), p(0.0, 4.0)),
            ],
            cx,
        );
        let corner = prism(
            vec![
                Segment::line(p(4.0, 0.0), p(4.0, 3.0)),
                Segment::arc(about, p(4.0, 3.0), p(3.0, 4.0), Sense::Forward),
                Segment::line(p(3.0, 4.0), p(0.0, 4.0)),
            ],
            cx,
        );
        for (body, hollow) in [(notch, true), (corner, false)] {
            let flat = |f: Face<'_>| f.outward_flat();
            let round = body.faces().find(|f| flat(*f).is_none()).unwrap();
            let mut walls = 0;
            for u in round.uses() {
                let other = u.edge().fins().map(|x| x.face).find(|&g| g != round.id());
                let wall = body.face(other.unwrap()).unwrap();
                if flat(wall).unwrap().1.z.abs() > 0.5 {
                    continue;
                }
                walls += 1;
                let ask = |budget: &mut Budget, stop: &Stop| {
                    hollow_net(&body, round, wall, &mut CapWork { budget, stop })
                };
                let mut all = Budget::unlimited();
                assert_eq!(ask(&mut all, &Stop::new()).unwrap(), hollow);
                let took = all.used();
                assert_eq!(ask(&mut Budget::new(took), &Stop::new()).unwrap(), hollow);
                let short = ask(&mut Budget::new(took - 1), &Stop::new());
                assert!(matches!(short, Err(OffsetError::Exhausted)), "{short:?}");
                let stop = Stop::new();
                stop.set();
                let stopped = ask(&mut Budget::unlimited(), &stop);
                assert!(matches!(stopped, Err(OffsetError::Stopped)), "{stopped:?}");
                // a flat face is no round, whichever way it is asked
                assert!(
                    !hollow_net(
                        &body,
                        wall,
                        round,
                        &mut CapWork {
                            budget: &mut Budget::unlimited(),
                            stop: &Stop::new(),
                        },
                    )
                    .unwrap()
                );
            }
            assert_eq!(walls, 2);
        }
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

    /// A bar of radius 20 and a hole of radius 4 across it, 12 off its axis: reached by a wall of 2
    /// but for the rounding, and not by 1.9. The reading is paid for, and stopped or short says so.
    #[test]
    fn a_cross_hole_is_told_by_the_wall_that_brings_it_to_the_side() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let bar = scx_make::cylinder(&Frame::WORLD, mm(20.0), mm(30.0), cx).unwrap();
        let at = Frame::new(Point3::new(-60.0, 12.0, 28.0), Vec3::X, Vec3::Y).unwrap();
        let hole = scx_make::cylinder(&at, mm(4.0), mm(120.0), cx).unwrap();
        let b = boolean(&bar.body, &hole.body, BooleanOp::Subtract, cx).unwrap();
        let b = b.body;
        let none = BTreeSet::new();
        let read = |wall: f64, budget: &mut Budget| {
            CrossHoles::of(&b, &none, -wall, budget, cx).map(|c| c.map(|c| c.holes))
        };
        let hollow: BTreeSet<FaceId> =
            (b.faces().filter(|&f| hollow_round(f)).map(Face::id)).collect();
        let all = &mut Budget::unlimited();
        assert_eq!(read(2.0, all).unwrap().as_ref(), Some(&hollow));
        let work = all.used();
        assert_eq!(read(1.9, all).unwrap(), None);
        assert_eq!(read(-2.0, all).unwrap(), None);
        assert!(read(2.0, &mut Budget::new(work)).unwrap().is_some());
        let e = read(2.0, &mut Budget::new(work - 1)).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted);
        // open at the hole it is no cross hole of the shell
        let open = CrossHoles::of(&b, &hollow, -2.0, all, cx).unwrap();
        assert!(open.is_none());
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        stop.set();
        let stopped = Cx::new(cx.doc, &settings, &mut scratch, &stop, &NoTrace);
        let e = CrossHoles::of(&b, &none, -2.0, all, &stopped)
            .err()
            .unwrap();
        assert_eq!(e.kind(), ErrorKind::Cancelled);
    }

    /// What `read` takes of a budget: it fits in that and not in one unit less, and a stop set before it
    /// ends it as a stop with nothing spent.
    fn paid<T>(mut read: impl FnMut(&mut Budget, &mut Cx<'_>) -> Result<T, OffsetError>) -> u64 {
        let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
        let (go, set) = (Stop::new(), Stop::new());
        set.set();
        let mut look = |budget: &mut Budget, stop: &Stop| {
            read(
                budget,
                &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace),
            )
            .map(|_| ())
        };
        let mut all = Budget::unlimited();
        look(&mut all, &go).unwrap();
        let took = all.used();
        look(&mut Budget::new(took), &go).unwrap();
        for grant in [0, took / 3, took / 2, took - 1] {
            let short = look(&mut Budget::new(grant), &go);
            assert_eq!(short, Err(OffsetError::Exhausted), "{grant} of {took}");
        }
        let mut stopped = Budget::unlimited();
        assert_eq!(look(&mut stopped, &set), Err(OffsetError::Stopped));
        assert_eq!(stopped.used(), 0);
        took
    }

    /// `b` with the first straight pcurve of its face `id` as a spline of degree one through `n` points of
    /// it. Its shells' sides are not checked: that reads the boxes.
    fn long_side(b: &Brep, id: FaceId, n: u32) -> Brep {
        let mut d = b.edit();
        let uses = (d.face_mut(id).unwrap().loops.iter_mut()).flat_map(|l| &mut l.uses);
        let (curve, interval) = (uses.map(|u| &mut u.geom))
            .find_map(|geom| match geom {
                UseGeom::Pcurve { curve, interval } if matches!(curve, Curve2::Line(_)) => {
                    Some((curve, *interval))
                }
                _ => None,
            })
            .unwrap();
        let (from, to) = (interval.min(), interval.max());
        let at = |k: u32| match k {
            k if k + 1 == n => to,
            k => from + (to - from) * f64::from(k) / f64::from(n - 1),
        };
        let stops: Vec<f64> = (0..n).map(at).collect();
        let points = stops.iter().map(|&t| curve.point(t)).map(|p| [p.x, p.y]);
        let points = points.collect();
        let knots = [&[from], &stops[..], &[to]].concat();
        let knots = KnotVector::new(1, knots).unwrap();
        let spline = NurbsCurve::new(knots, points, None).unwrap();
        *curve = Curve2::Nurbs(std::sync::Arc::new(spline));
        d.finish_unoriented(&Document::default()).unwrap().0
    }

    /// Row PF14087 (1447P): a tube, which has no cross hole, and a bar with one the wall leaves
    /// alone. The box of the bore and of the bar's side is paid for before it is read however long its trim is, the same
    /// whether it was read before; a short budget and a stop leave it unread.
    #[test]
    fn the_look_for_a_cross_hole_pays_for_a_long_trim_before_it_reads_it() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let bar = scx_make::cylinder(&Frame::WORLD, mm(20.0), mm(30.0), cx).unwrap();
        let mut less = |at: Frame, r: f64| {
            let tool = scx_make::cylinder(&at, mm(r), mm(120.0), cx).unwrap();
            let cut = boolean(&bar.body, &tool.body, BooleanOp::Subtract, cx);
            cut.unwrap().body
        };
        let along = Frame::new(Point3::new(0.0, 0.0, -60.0), Vec3::Z, Vec3::X).unwrap();
        let across = Frame::new(Point3::new(-60.0, 12.0, 15.0), Vec3::X, Vec3::Y).unwrap();
        let (tube, crossed) = (less(along, 5.0), less(across, 4.0));
        let id = |b: &Brep, hollow: bool| {
            let round = |f: &Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
            let mut of = b.faces().filter(round);
            of.find(|&f| hollow_round(f) == hollow).unwrap().id()
        };
        let none = BTreeSet::new();
        for (b, hollow, wall) in [(&tube, true, 1.0), (&crossed, false, 1.0)] {
            let face = id(b, hollow);
            let look = |b: &Brep, budget: &mut Budget, cx: &Cx<'_>| {
                CrossHoles::of(b, &none, -wall, budget, cx).map(|found| found.is_none())
            };
            let mut took = Vec::new();
            for n in [16, 256, 4096] {
                let long = || long_side(b, face, n);
                let read = |b: &Brep| b.face(face).unwrap().uv_box_is_read();
                let (first, budget) = (long(), &mut Budget::unlimited());
                assert!(!read(&first));
                assert!(look(&first, budget, cx).unwrap());
                let whole = budget.used();
                assert!(read(&first));
                // read before or not, it takes the same
                for b in [&first, &long()] {
                    let budget = &mut Budget::new(whole);
                    assert!(look(b, budget, cx).unwrap());
                    assert_eq!(budget.used(), whole);
                    let short = look(b, &mut Budget::new(whole - 1), cx);
                    assert_eq!(short, Err(OffsetError::Exhausted));
                }
                let b = long();
                let short = look(&b, &mut Budget::new(16), cx);
                assert_eq!(short, Err(OffsetError::Exhausted), "{n}");
                assert!(!read(&b), "{n}");
                took.push(whole);
            }
            let [few, more, most] = took[..] else {
                panic!("three")
            };
            // a few points to a unit: what is added for them grows as they do
            let (up, on) = ((more - few) as f64 / 240.0, (most - more) as f64 / 3840.0);
            assert!(on > 0.1 && (up / on - 1.0).abs() < 0.5, "{took:?}");
            let b = long_side(b, face, 4096);
            let stop = Stop::new();
            stop.set();
            let (settings, mut scratch) = (Settings::new(), Scratch::new());
            let set = Cx::new(cx.doc, &settings, &mut scratch, &stop, &NoTrace);
            let stopped = look(&b, &mut Budget::unlimited(), &set);
            assert_eq!(stopped, Err(OffsetError::Stopped));
            assert!(!b.face(face).unwrap().uv_box_is_read());
        }
    }

    /// Row PF14087 (1447P): the readings a shell with sharp walls makes before its offset are out of the
    /// budget handed in, and a spent one or a stop is no miss: the pockets of a body that touches itself
    /// nowhere, bores that meet, a bore that breaks out and the thin pins.
    #[test]
    fn what_is_read_of_a_body_before_its_offset_is_out_of_one_budget() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let none = BTreeSet::new();
        let meeting = floored_beside_through(5.0, cx);
        let wide = drilled(&[([20.0, 20.0, 0.0], Vec3::Z, 19.5, 20.0)], cx);
        let at = Frame::new([8.0, 8.0, 40.0].into(), Vec3::Z, Vec3::X).unwrap();
        let pin = scx_make::cylinder(&at, mm(0.5), mm(4.0), cx).unwrap().body;
        let pinned = drilled(&[([20.0, 20.0, 0.0], Vec3::Z, 5.0, 20.0)], cx);
        let pinned = boolean(&pinned, &pin, BooleanOp::Union, cx).unwrap().body;
        let all = pockets(&meeting, &mut Budget::unlimited(), cx)
            .unwrap()
            .unwrap();
        let found = paid(|look, cx| {
            let read = Pockets::of(&meeting, &none, look, cx)?;
            assert!(read.apart.is_none());
            assert_eq!(read.found.map(|f| f.len()), Some(all.len()));
            Ok(())
        });
        let meet = paid(|look, cx| {
            let meet = bores_meet(&meeting, &none, -2.0, look, cx)?;
            assert!(meet);
            Ok(())
        });
        // the pockets are read for it once
        assert!(meet > found - meeting.edge_slots() as u64, "{meet} {found}");
        paid(|look, cx| {
            let out = breaks_out(&wide, &none, -1.0, look, cx)?;
            assert!(out);
            Ok(())
        });
        paid(|look, cx| {
            let pins = crate::thin::thin_pins(&pinned, &none, mm(-1.0), look, cx)?;
            assert_eq!(pins.len(), 2);
            Ok(())
        });
    }

    /// Two banks of `n` bores of radius 0.1 through a block 100 x 40 x 100, one along z and one along x, each bore
    /// of one 1 off the nearest of the other: with the wall 1, every bore of one bank is near every one of the
    /// other. The bores of a bank are parallel, so the first is near none of its own and is proved to overlap
    /// the first of the other bank: `n` comparisons of the `n (2n - 1)` there are.
    #[test]
    fn bores_are_compared_up_to_the_first_two_that_meet() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let none = BTreeSet::new();
        let banks = |n: u32, cx: &mut Cx<'_>| {
            let block = scx_make::block(&Frame::WORLD, [100.0, 40.0, 100.0].map(mm), cx);
            let at = |i| 40.0 + f64::from(i);
            let along_z = (0..n).map(|i| ([at(i), 19.5, 0.0], Vec3::Z, Vec3::X));
            let along_x = (0..n).map(|i| ([0.0, 20.5, at(i)], Vec3::X, Vec3::Y));
            along_z
                .chain(along_x)
                .fold(block.unwrap().body, |b, (from, along, x)| {
                    let at = Frame::new(from.into(), along, x).unwrap();
                    let tool = scx_make::cylinder(&at, mm(0.1), mm(100.0), cx).unwrap();
                    boolean(&b, &tool.body, BooleanOp::Subtract, cx)
                        .unwrap()
                        .body
                })
        };
        for n in [2, 4, 8, 16] {
            let body = banks(n, cx);
            let free = Stop::new();
            let mut all = Budget::unlimited();
            let work = &mut work_of(&mut all, &free);
            let bores: Vec<Bore> = (body.faces())
                .filter_map(|f| Bore::of(f, work).unwrap())
                .collect();
            let (n, held) = (n as usize, bores.len());
            assert_eq!(held, 2 * n);
            // Every pair before the next one has been compared.
            let compared = |near: &NearBores<'_>| {
                let (i, j) = near.at;
                (0..i).map(|k| held - 1 - k).sum::<usize>() + j - i - 1
            };
            let mut near = NearBores::of(&bores, 1.0);
            let meet = near_bores_meet(&body, &none, &mut near, &mut Budget::unlimited(), cx);
            assert_eq!((meet, compared(&near)), (Ok(true), n));
            assert!(bores_meet(&body, &none, -1.0, &mut Budget::unlimited(), cx).unwrap());

            // Asked for to the end, each comparison is one unit, and a spent budget ends it where it is spent.
            let pairs = n * (2 * n - 1);
            let (mut near, mut look) = (NearBores::of(&bores, 1.0), Budget::unlimited());
            while near.next(&mut work_of(&mut look, &free)).unwrap().is_some() {}
            assert_eq!(look.used(), pairs as u64);
            let (mut near, mut short) = (NearBores::of(&bores, 0.01), Budget::new(n as u64));
            let ended = near.next(&mut work_of(&mut short, &free)).err();
            assert_eq!((ended, compared(&near)), (Some(OffsetError::Exhausted), n));

            // A stop set between two pairs is seen before the next comparison.
            let (stop, mut look) = (Stop::new(), Budget::unlimited());
            let mut near = NearBores::of(&bores, 1.0);
            assert!(near.next(&mut work_of(&mut look, &stop)).unwrap().is_some());
            stop.set();
            let ended = near.next(&mut work_of(&mut look, &stop)).err();
            assert_eq!((ended, compared(&near)), (Some(OffsetError::Stopped), n));
        }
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

    /// [`resting`] for a wall of 1, with all the work it asks.
    fn staying(
        b: &Brep,
        made: &Changes,
        opened: &BTreeSet<FaceId>,
        cx: &Cx<'_>,
    ) -> BTreeSet<FaceId> {
        let work = &mut CapWork {
            budget: &mut Budget::unlimited(),
            stop: cx.stop,
        };
        let came = records(b, made, opened, work).unwrap();
        resting(b, &came, opened.len() > 1, mm(1.0), work).unwrap()
    }

    /// Row PF11361: a pocket that runs in under a bar on the block's top. In its material the bar's
    /// underside and the top beside it are one face, a wall and a cap, by either record the Boolean
    /// gives it: the top's own face where the pocket takes all of it, with the underside in the
    /// merges alone, or a new one that names both. It stays, with the underside known.
    #[test]
    fn a_cap_that_is_one_face_with_a_pockets_wall_is_known_as_both() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        for (low, wide, kept) in [(-1.0, 22.0, true), (3.0, 8.0, false)] {
            let mut made = |at: [f64; 3], size: [f64; 3]| {
                let at = Frame::new(at.into(), Vec3::Z, Vec3::X).unwrap();
                scx_make::block(&at, size.map(mm), cx).unwrap().body
            };
            let blk = made([0.0; 3], [20.0, 20.0, 10.0]);
            let bar = made([0.0, 8.0, 10.0], [20.0, 4.0, 3.0]);
            let tool = made([low, low, 4.0], [wide, 10.0 - low, 6.0]);
            let a = boolean(&blk, &bar, BooleanOp::Union, cx).unwrap().body;
            let body = boolean(&a, &tool, BooleanOp::Subtract, cx).unwrap().body;
            let lump = boolean(&a, &body, BooleanOp::Subtract, cx).unwrap();
            let up = |f: &Face<'_>| outward_plane(*f).is_some_and(|(_, n)| n.dot(Vec3::Z) > 0.5);
            let mut tops = lump.body.faces().filter(up).map(Face::id);
            let (top, None) = (tops.next().unwrap(), tops.next()) else {
                panic!("one top");
            };
            assert_eq!(lump.changes.faces.origins(top).is_none(), kept, "{low}");
            let of: Vec<Origin> = came_of(&lump.changes, top).collect();
            let under = |x: FaceId| {
                let (at, n) = outward_plane(body.face(x).unwrap()).unwrap();
                n.dot(Vec3::Z) < -0.5 && (at.z - 10.0).abs() < 1e-9
            };
            let walls = (of.iter())
                .filter(|o| matches!(o, Origin::Operand(_, Entity::Face(x)) if under(*x)));
            assert_eq!(walls.count(), 1, "{low}: {of:?}");
            assert!(of.iter().any(|o| matches!(o, Origin::Face(_))), "{of:?}");
            let shut = BTreeSet::new();
            let stay = staying(&lump.body, &lump.changes, &shut, cx);
            assert!(stay.contains(&top), "{low}");
            // an opening in the plane of the underside is named by either record too, where the
            // face moves
            let across = of.iter().find_map(|o| match o {
                Origin::Face(x) => Some(*x),
                _ => None,
            });
            let across = across.unwrap();
            let mouth = Mouth {
                face: across,
                on: lump.body.face(top).unwrap().surface().clone(),
                past: vec![(across, None)],
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let work = &mut CapWork {
                budget: &mut budget,
                stop: &stop,
            };
            let asks = [(top, mm(1.0))];
            let grown = (&lump.body, asks.as_slice(), &lump.body);
            let came = records(&lump.body, &lump.changes, &shut, work).unwrap();
            let named = under_opening(&[mouth], &came, grown, work).unwrap();
            assert_eq!(named, Some(across), "{low}");
        }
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
            let made = cavity(
                &body,
                &BTreeSet::new(),
                mm(-t),
                Join::Extend,
                &mut Budget::unlimited(),
                cx,
            )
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

    /// A block on [`leaning_pocket`]'s top, its corner and size along x and y: 0.04 past the leaning wall.
    const BESIDE: [f64; 4] = [32.29, 25.0, 6.0, 8.0];
    /// One over the edge of the mouth at y = 24, by 2: its underside there is one face with the pocket's cap.
    const OVER: [f64; 4] = [26.0, 20.0, 4.0, 6.0];

    /// Row PF11498: a block 60 x 60 x 20 with a pocket from (22.25, 24) to (32.25, 33.5) in its top, 7.75 deep, whose
    /// wall at x = 32.25 leans out below the top by 1 in 2, so that its cap moves under a wall of 0.75. Beside it
    /// may stand a round `post` over the near corner, 0.816 from it once inset, and a `block` from z = 20 on.
    /// The mitre of the grown pocket runs into the post over the top, which no wall asks for; the
    /// thickness of the leaning wall runs into the block over the top, and is asked for.
    fn leaning_pocket(post: bool, square: Option<[f64; 4]>, cx: &mut Cx<'_>) -> Brep {
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let cube = |x: f64, y: f64, z: f64, size: [f64; 3], cx: &mut Cx<'_>| {
            let made = scx_make::block(&at(x, y, z), size.map(mm), cx).unwrap();
            made.body
        };
        let two = |a: &Brep, b: &Brep, op, cx: &mut Cx<'_>| boolean(a, b, op, cx).unwrap().body;
        let mut body = cube(0.0, 0.0, 0.0, [60.0, 60.0, 20.0], cx);
        if post {
            let post = scx_make::cylinder(&at(19.0, 22.0, 20.0), mm(3.75), mm(3.75), cx).unwrap();
            body = two(&body, &post.body, BooleanOp::Union, cx);
        }
        if let Some([x, y, long, wide]) = square {
            let square = cube(x, y, 20.0, [long, wide, 3.75], cx);
            body = two(&body, &square, BooleanOp::Union, cx);
        }
        let tool = cube(22.25, 24.0, 12.25, [16.0, 9.5, 7.75], cx);
        // the stock past the leaning wall
        let out = Vec3::new(2.0, 0.0, 1.0).normalized().unwrap().as_vec();
        let from = Point3::new(32.25, 0.0, 20.0) - Vec3::Y.cross(out) * 50.0;
        let lean = Frame::new(from, out, Vec3::Y.cross(out)).unwrap();
        let past = scx_make::block(&lean, [100.0, 60.0, 50.0].map(mm), cx).unwrap();
        let tool = two(&tool, &past.body, BooleanOp::Subtract, cx);
        two(&body, &tool, BooleanOp::Subtract, cx)
    }

    /// Row PF11498: the cavity of [`leaning_pocket`] by hand, with the post, a block, or both. The mitre
    /// takes nothing of the post over the top. Below the top it takes the corner, as any mitre does. Of the
    /// block beside, all is taken that is nearer than the wall to the leaning wall; of the one over the
    /// mouth, the wall over its underside. All steps are on the shell's one balance, where a piece stays
    /// and where none does.
    #[test]
    fn a_mitre_past_a_moved_cap_takes_no_cavity() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let t = 0.75;
        let off = t * 1.25_f64.sqrt();
        // the grown pocket from z = 11.5 to 19.25, 8.5 to 0.75 under the top
        let pocket = 11.0 * ((10.0 + t + off) * 7.75 + (8.5 * 8.5 - t * t) / 4.0);
        // the disc of radius 3 past u = 2.5 and v = 1.25
        let end = (9.0 - 1.25 * 1.25_f64).sqrt();
        let under = |u: f64| 0.5 * (u * (9.0 - u * u).sqrt() + 9.0 * fmath::asin(u / 3.0));
        let corner = under(end) - under(2.5) - 1.25 * (end - 2.5);
        // what the mitre took above the top
        assert!(corner * t > 0.03);
        // the wall behind the leaning one, in the block's inset from z = 19.25 up
        let deep = off - 0.79 + t / 2.0;
        for (post, square) in [
            (true, None),
            (true, Some(BESIDE)),
            (false, Some(BESIDE)),
            (true, Some(OVER)),
        ] {
            let mut want = 58.5 * 58.5 * 18.5 - pocket;
            if post {
                want += PI * 9.0 * 3.75 - corner * t;
            }
            if square == Some(BESIDE) {
                want += 6.5 * (4.5 * 3.75 - deep * deep);
            }
            if square == Some(OVER) {
                want += 2.5 * (4.5 * 3.75 - 2.0 * 1.5);
            }
            let body = leaning_pocket(post, square, cx);
            let mut ask = |limit: u64| {
                let look = &mut Budget::new(limit);
                let made = cavity(&body, &BTreeSet::new(), mm(-t), Join::Extend, look, cx);
                (made, look.used())
            };
            let (made, all) = ask(u64::MAX);
            let got = volume(
                &made.unwrap().unwrap().body,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            assert!((got - want).abs() < 1e-6, "{got}, by hand {want}");
            let (exact, spent) = ask(all);
            assert!(matches!(exact, Ok(Some(_))), "{exact:?}");
            assert_eq!(spent, all);
            // Of any limit it runs out on, all is told; a step that sees it can't pay may end before it charges.
            for limit in (0..all).step_by(13) {
                let (short, spent) = ask(limit);
                assert!(
                    matches!(&short, Err(e) if e.kind() == ErrorKind::Exhausted) && spent >= limit,
                    "{limit} of {all}: {spent}, {short:?}"
                );
            }
            for limit in [0, 1, all / 4, all / 2, all - all / 8, all - 1] {
                let (short, spent) = ask(limit);
                assert!(
                    matches!(&short, Err(e) if e.kind() == ErrorKind::Exhausted),
                    "{limit} of {all}: {short:?}"
                );
                assert!(spent >= limit, "{limit} of {all}: {spent}");
            }
        }
    }

    /// Row PF11498: a wall of the cavity on a net of four poles whose trim has 10,000 points, beside the same wall with a
    /// plain trim; the net ends 1e-9 short of the wall all round. The look whether the cavity stands past a cap pays for all that it reads of the trim, on a
    /// box that is read already too. A grant that is short ends it wherever it runs out, before the box is found and
    /// in the test of the box's sides, and a stop before anything is read.
    #[test]
    fn a_long_trim_is_paid_for_where_a_cavity_is_looked_at() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let block = scx_make::block(&Frame::WORLD, [4.0, 3.0, 2.0].map(mm), &mut plain.cx(&doc));
        let nets = scx_bodyq::nurbs_twin(&block.unwrap().body, &[])
            .unwrap()
            .body;
        let wall = nets.faces().next().unwrap();
        let Surface::Nurbs(net) = wall.surface() else {
            panic!("no net")
        };
        let (wall, d, by) = (wall.id(), net.domain(), 1e-9);
        let short = Extent2d::from_bounds(
            d.x_min() + by,
            d.y_min() + by,
            d.x_max() - by,
            d.y_max() - by,
        );
        let short = net.restrict(&short.unwrap()).unwrap();
        let mut draft = nets.edit();
        draft.face_mut(wall).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(short));
        let nets = draft.finish(&doc).unwrap().0;
        let caps = BTreeMap::from([(wall, (Point3::new(0.0, 0.0, 2.5), Vec3::Z))]);
        let look = |b: &Brep, grant: u64, stop: &Stop| {
            let budget = &mut Budget::new(grant);
            let past = stands_past(b, &caps, &mut CapWork { budget, stop });
            (past, budget.used())
        };
        let long = || long_trim(&nets, wall, 10_000);
        let told = |b: &Brep| Told::of(b.face(wall).unwrap());
        let (few, many) = (told(&nets), told(&long()));
        assert!(many.outline - few.outline >= 9_998, "{few:?} {many:?}");
        assert!(many.reach - few.reach >= 9_998, "{few:?} {many:?}");
        let all = |b: &Brep| -> u64 {
            let each = |f: Face<'_>| f.uses().count() as u64 + Told::of(f).hair();
            b.faces().map(each).sum()
        };
        let (go, set) = (Stop::new(), Stop::new());
        set.set();
        for (b, whole) in [(nets.clone(), all(&nets)), (long(), all(&long()))] {
            for _ in 0..2 {
                assert!(matches!(look(&b, whole, &go), (Ok(false), used) if used == whole));
            }
            let (short, _) = look(&b, whole - 1, &go);
            assert!(matches!(short, Err(OffsetError::Exhausted)));
        }
        // The wall is looked at first: its four sides and poles, then its trim.
        let found = 8 + many.outline + many.parts;
        let cuts = |from: u64, over: u64| (0..6).map(move |k| from + over * k / 6);
        let grants = cuts(0, found).chain([found - 1]);
        for grant in grants.chain(cuts(found, many.reach)) {
            let b = long();
            let (short, used) = look(&b, grant, &go);
            assert!(matches!(short, Err(OffsetError::Exhausted)), "{grant}");
            assert!(used > grant, "{grant}: {used}");
            let read = b.face(wall).unwrap().uv_box_is_read();
            assert_eq!(read, grant >= found, "{grant} of {found}");
        }
        let b = long();
        assert!(matches!(
            look(&b, u64::MAX, &set),
            (Err(OffsetError::Stopped), 0)
        ));
        assert!(!b.face(wall).unwrap().uv_box_is_read());
    }

    /// Row PF11498: the sides of a face are counted and paid for loop by loop, those of a hole after the outer ones.
    #[test]
    fn a_face_is_paid_for_loop_by_loop() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let body = holed(&mut plain.cx(&doc));
        let top = body.faces().find(|f| f.loops().count() == 2).unwrap();
        let sides: Vec<u64> = top.loops().map(|l| l.uses().len() as u64).collect();
        let stop = &Stop::new();
        for (grant, spent) in [(0, sides[0]), (sides[0], sides[0] + sides[1])] {
            let budget = &mut Budget::new(grant);
            let short = pay_for(top, &mut CapWork { budget, stop });
            assert!(matches!(short, Err(OffsetError::Exhausted)));
            assert_eq!(budget.used(), spent);
        }
    }

    /// Row PF11498 beside PF10834: an opening whose surface a wall of the pocket lies on, past an edge of the
    /// face over the pocket. With the cap standing nothing is taken under it. With a piece taken over the cap,
    /// alone or beside one that stays, the shell is refused by the opening's name, as where the whole growth is.
    #[test]
    fn a_piece_taken_over_a_cap_is_asked_about_the_openings() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        for (post, square) in [(true, None), (true, Some(BESIDE)), (false, Some(BESIDE))] {
            let body = leaning_pocket(post, square, cx);
            let pocket = pockets(&body, &mut Budget::unlimited(), cx)
                .unwrap()
                .unwrap()
                .remove(0)
                .faces;
            let filled = scx_local::delete_picks_alone(&body, &pocket, cx).unwrap();
            let inner: Vec<_> = (filled.body.faces()).map(|f| (f.id(), mm(-0.75))).collect();
            let inner = offset_body_by(&filled.body, &inner, Join::Extend, cx).unwrap();
            let lump = boolean(&filled.body, &body, BooleanOp::Subtract, cx).unwrap();
            let (b, stop) = (&lump.body, &Stop::new());
            let budget = &mut Budget::unlimited();
            let work = &mut CapWork { budget, stop };
            let came = records(b, &lump.changes, &BTreeSet::new(), work).unwrap();
            let caps = moved_caps(b, &came, &BTreeSet::new(), work).unwrap();
            assert_eq!(caps.len(), 1);
            assert!(stands_past(&inner.body, &caps, work).unwrap());
            let asks: Vec<_> = b.faces().map(|f| (f.id(), mm(0.75))).collect();
            let wall = (b.faces()).find(|f| !caps.contains_key(&f.id())).unwrap();
            let past = (caps.keys().flat_map(|c| &came[c].caps))
                .map(|&f| (f, None))
                .collect();
            let mouth = Mouth {
                face: pocket[0],
                on: wall.surface().clone(),
                past,
            };
            let lump = (b, asks.as_slice(), &came);
            let budget = &mut Budget::unlimited();
            let mut bare = Vec::new();
            let mouth = slice::from_ref(&mouth);
            let got = over_caps(inner, lump, &caps, &mut bare, mouth, budget, cx);
            if square.is_some() {
                assert!(matches!(
                    got,
                    Err(Unsplit::Named(ShellWhy::OpeningLost { face })) if face == pocket[0]
                ));
            } else {
                assert!(got.is_ok());
            }
        }
    }

    /// Row PF11498: what let a piece stay is said of the cavity once, with none, one or two others taken, its
    /// work not again. Of a step that only decided, what it left unproven is, and nothing else.
    #[test]
    fn what_lets_a_piece_stay_is_said_also_where_none_is_taken() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let body = three(cx);
        let lumps: Vec<RegionId> = body.lumps().collect();
        let takes: Vec<Brep> = (lumps[..2].iter())
            .map(|&l| body.part(&[l], &doc).unwrap().0)
            .collect();
        let on = |kind| Warning {
            entity: Entity::Region(RegionId::OUTSIDE),
            kind,
        };
        let owed = on(WarningKind::Decided {
            owed: Owed::PointClass,
        });
        let step = Report::new(
            vec![owed, on(WarningKind::Coincident)],
            Vec::new(),
            Vec::new(),
            1_000_000,
        );
        let said = debts(step);
        assert_eq!((said.warnings.as_slice(), said.work), (&[owed][..], 0));
        let said = said.plus_work(1_000_000);
        for count in 0..=2 {
            let made = Done::new(body.clone(), Changes::default(), Report::empty(7));
            let budget = &mut Budget::unlimited();
            let left = less_excused(made, said.clone(), &takes[..count], budget, cx)
                .ok()
                .unwrap();
            assert_eq!(left.body.lumps().count(), 3 - count);
            let told = left.report;
            let times = told.warnings.iter().filter(|w| **w == owed).count();
            assert_eq!((times, told.work), (1, 7), "{count}");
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
            let made = cavity(
                &body,
                &opened,
                mm(-t),
                Join::Extend,
                &mut Budget::unlimited(),
                cx,
            )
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
            let stay = staying(&lump.body, &lump.changes, &opened, cx);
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
                let split = cavity(
                    &body,
                    &opened,
                    mm(-t),
                    Join::Extend,
                    &mut Budget::unlimited(),
                    cx,
                )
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
        let faces: Vec<FaceId> = (pockets(&body, &mut Budget::unlimited(), cx)
            .unwrap()
            .unwrap()
            .into_iter())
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

    /// A block with a pocket that runs in under a bar on its top by a wall that leans, beside which no
    /// prism is made, and with `across` by the wall over there too, which is square to the top.
    fn under_bar(across: bool, cx: &mut Cx<'_>) -> Brep {
        let made = |at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
            let at = Frame::new(at.into(), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, size.map(mm), cx).unwrap().body
        };
        let corners = [[18.0, 12.0], [18.0, 50.0], [6.25, 50.0], [11.0, 12.0]];
        let corners = corners.map(|[x, z]| Point2::new(x, z));
        let sides = (0..4).map(|i| Segment::line(corners[i], corners[(i + 1) % 4]));
        let region = Region::new(sides.collect(), Vec::new(), Resolution::DEFAULT).unwrap();
        // x along the section's x and z along its y
        let at = Frame::new(Point3::new(0.0, 26.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
        let tool = extrude(&region, &at, Span::new(mm(0.0), mm(12.0)), cx)
            .unwrap()
            .body;
        let blk = made([0.0; 3], [30.0, 40.0, 20.0], cx);
        let body = boolean(&blk, &tool, BooleanOp::Subtract, cx).unwrap().body;
        let long = if across { 14.0 } else { 4.0 };
        let bar = made([7.0, 18.0, 20.0], [long, 4.0, 3.0], cx);
        boolean(&body, &bar, BooleanOp::Union, cx).unwrap().body
    }

    /// Row PF11361: the records of a lump's faces, the walls behind a pocket's walls in a cap and the
    /// second growth are on the shell's one balance. Of the grants under what the shell takes, six are
    /// tried, from none to one short: each ends as spent, with more than itself counted. The exact
    /// grant is enough and counts the same. Which step a grant ends in is not looked at here.
    #[test]
    fn the_walls_in_a_cap_are_on_one_balance() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let shut = BTreeSet::new();
        let mut used = Vec::new();
        for across in [false, true] {
            let body = under_bar(across, cx);
            let mut ask = |limit: u64| {
                let look = &mut Budget::new(limit);
                let made = cavity(&body, &shut, mm(-1.0), Join::Extend, look, cx);
                (made.map(|m| m.is_some()), look.used())
            };
            let (made, all) = ask(u64::MAX);
            assert!(matches!(made, Ok(true)), "{made:?}");
            let (exact, spent) = ask(all);
            assert!(matches!(exact, Ok(true)), "{exact:?}");
            assert_eq!(spent, all);
            // Of any limit it runs out on, all is told; a step that sees it can't pay may end before it charges.
            for limit in (0..all).step_by(13) {
                let (short, spent) = ask(limit);
                assert!(
                    matches!(&short, Err(e) if e.kind() == ErrorKind::Exhausted) && spent >= limit,
                    "{limit} of {all}: {spent}, {short:?}"
                );
            }
            for limit in [0, 1, all / 4, all / 2, all - all / 8, all - 1] {
                let (short, spent) = ask(limit);
                assert!(
                    matches!(&short, Err(e) if e.kind() == ErrorKind::Exhausted),
                    "{limit} of {all}: {short:?}"
                );
                assert!(spent > limit, "{limit} of {all}: {spent}");
            }
            used.push(all);
        }
        assert!(used[1] > used[0], "{used:?}");
    }

    /// Row PF11361: what is told of a piece beside a wall in a cap: in the wall, clear of it, or not
    /// told, where it is both, and where the wall's own bounds are not read.
    #[test]
    fn a_piece_is_told_from_the_wall_it_stands_by() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let flat = |out: Vec3, at: [f64; 3], most: f64| Bound::Flat {
            at: at.into(),
            out,
            most,
        };
        // behind the top z 0 of a square 4 across, its side at x 4 a corner's
        let square = [
            flat(-Vec3::X, [0.0; 3], 0.0),
            flat(Vec3::X, [4.0, 0.0, 0.0], 1.0),
            flat(-Vec3::Y, [0.0; 3], 0.0),
            flat(Vec3::Y, [0.0, 4.0, 0.0], 0.0),
        ];
        // and behind a disc of radius 2 about (2, 2)
        let disc = [Bound::Round {
            at: Point3::new(2.0, 2.0, 0.0),
            z: Vec3::Z,
            r: 2.0,
        }];
        let mut ask = |bounds: &[Bound], at: [f64; 3], size: [f64; 3]| {
            let at = Frame::new(at.into(), Vec3::Z, Vec3::X).unwrap();
            let part = scx_make::block(&at, size.map(mm), cx).unwrap().body;
            let top = (Point3::new(0.0, 0.0, 0.0), -Vec3::Z);
            walled(
                &part,
                top,
                bounds,
                (1.0, 1e-5),
                &mut Budget::unlimited(),
                cx,
            )
            .ok()
        };
        // in the wall, in the corner's part of it, past the wall's height, past a side, over one
        for (at, size, told) in [
            ([1.0, 1.0, 0.0], [2.0, 2.0, 1.0], Some(true)),
            ([3.0, 1.0, 0.0], [2.0, 2.0, 1.0], Some(true)),
            ([1.0, 1.0, 1.0], [2.0, 2.0, 1.0], Some(false)),
            ([1.0, 1.0, 0.5], [2.0, 2.0, 1.0], None),
            ([5.0, 1.0, 0.0], [2.0, 2.0, 1.0], Some(false)),
            ([-1.0, 1.0, 0.0], [2.0, 2.0, 1.0], None),
        ] {
            assert_eq!(ask(&square, at, size), Some(told), "{at:?}");
        }
        for (at, size, told) in [
            ([1.0, 1.0, 0.0], [2.0, 2.0, 1.0], Some(true)),
            ([4.5, 1.0, 0.0], [1.0, 2.0, 1.0], Some(false)),
            ([0.0, 0.0, 0.0], [2.0, 2.0, 1.0], None),
        ] {
            assert_eq!(ask(&disc, at, size), Some(told), "{at:?}");
        }
    }

    /// The same wall, stored anywhere on its own plane, side or axis, tells a piece alike; where the
    /// axis itself is lost to rounding, nothing is told.
    #[test]
    fn a_piece_is_told_alike_however_far_off_its_wall_is_stored() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let far = 1_099_511_627_776.0;
        let half = core::f64::consts::FRAC_1_SQRT_2;
        let (n, s) = (Vec3::new(half, half, 0.0), Vec3::new(half, -half, 0.0));
        let flat = |out: Vec3, at: Point3, most: f64| Bound::Flat { at, out, most };
        let o = Point3::ORIGIN;
        let mut ask = |at: Point3, bounds: &[Bound], from: [f64; 3], size: [f64; 3]| {
            let frame = Frame::new(from.into(), Vec3::Z, Vec3::X).unwrap();
            let part = scx_make::block(&frame, size.map(mm), cx).unwrap().body;
            let budget = &mut Budget::unlimited();
            walled(&part, (at, n), bounds, (1.0, 1e-5), budget, cx)
                .ok()
                .unwrap()
        };
        // a square wall behind x + y = 0, and a piece 2e-5 to 6e-5 behind it
        let h = 1.0 / 65_536.0;
        let thin = ([-3.0 * h, -3.0 * h, 0.0], [2.0 * h, 2.0 * h, 1.0]);
        for d in [0.0, far, -far] {
            let along = Point3::new(d, -d, 0.0);
            let square = [
                flat(s, o, 2.0),
                flat(-s, o, 2.0),
                flat(Vec3::Z, along, 2.0),
                flat(-Vec3::Z, along, 1.0),
            ];
            assert_eq!(ask(along, &square, thin.0, thin.1), Some(true), "{d}");
            // clear of it, before the wall and past its thickness, and over its plane
            let clear = [
                ([0.5, 0.5, 0.0], Some(false)),
                ([-1.5, -1.5, 0.0], Some(false)),
            ];
            for (from, told) in clear.into_iter().chain([([-0.25, -0.25, 0.0], None)]) {
                assert_eq!(
                    ask(along, &square, from, [0.5, 0.5, 1.0]),
                    told,
                    "{d} {from:?}"
                );
            }
            // a side of the same plane, that has the piece within it or past it by as little
            for (out, told) in [(n, true), (-n, false)] {
                let side = [flat(out, along, 0.0)];
                assert_eq!(ask(o, &side, thin.0, thin.1), Some(told), "{d}");
            }
            // a round about z, stored far along its axis
            let at = Point3::new(-0.25, -0.25, d);
            for (r, told) in [(0.5, Some(true)), (0.1, None)] {
                let round = [Bound::Round { at, z: Vec3::Z, r }];
                let part = ([-0.25, -0.25, 0.0], [0.2, 0.2, 1.0]);
                assert_eq!(ask(o, &round, part.0, part.1), told, "{d} {r}");
            }
        }
        // an oblique axis: near it is read, far along it its place is lost
        let z = Vec3::new(1.0, 2.0, 3.0) * (1.0 / 14.0_f64.sqrt());
        for (d, told) in [(0.0, Some(true)), (far, None), (-far, None)] {
            let round = [Bound::Round {
                at: o + z * d,
                z,
                r: 5.0,
            }];
            assert_eq!(
                ask(o, &round, [-0.5, -0.5, 0.0], [0.25, 0.25, 0.25]),
                told,
                "{d}"
            );
        }
    }

    /// A piece with an arc 2^45 turns round, whose top is 8e-5 past a side: the height at the top's
    /// rounded angle is short of the side, and the piece is not told by it, nor at the foot of the
    /// thickness, the mirror of it. A side and a thickness clear of the arc still tell it.
    #[test]
    fn a_piece_with_an_arc_far_round_is_not_told_by_its_rounded_top() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let far = 35_184_372_088_832.0 * core::f64::consts::TAU;
        let (sin, cos) = fmath::sin_cos(0.014);
        let (x, y) = (Vec3::new(cos, -sin, 0.0), Vec3::new(sin, cos, 0.0));
        let ends = [far - 0.5, far + 0.5];
        let [from, to] = ends.map(|t| {
            let (s, c) = fmath::sin_cos(t);
            let p = x * c + y * s;
            Point2::new(p.x, p.y)
        });
        let arc = Segment::Arc {
            centre: Point2::new(0.0, 0.0),
            start: from,
            end: to,
            sense: Sense::Forward,
        };
        let outer = vec![arc, Segment::line(to, from)];
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        let at = Point3::new(0.0, 0.0, -0.5);
        let level = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let made = scx_make::sheet(&[region], &level, cx).unwrap().body;
        let circle = Curve::Circle(
            Circle::new(Frame::new(at, Vec3::Z, x).unwrap(), mm(1.0), Sense::Forward).unwrap(),
        );
        let is_round = |e: &scx_brep::Edge<'_>| matches!(e.shape(), EdgeShape::Curve { curve, .. } if matches!(curve, Curve::Circle(_)));
        let round = made.edges().find(is_round).unwrap().id();
        let face = made.faces().next().unwrap().id();
        let mut d = made.edit();
        d.edge_mut(round).unwrap().shape = EdgeShape::Curve {
            curve: circle,
            interval: Extent1d::new(ends[0], ends[1]).unwrap(),
        };
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        d.write_pcurves_fitting(face, &doc, Proofs::Prove, budget, &stop)
            .unwrap();
        let part = d.finish(&doc).unwrap().0;
        let side = |x: f64| Bound::Flat {
            at: Point3::new(x, 0.0, 0.0),
            out: Vec3::X,
            most: 0.0,
        };
        let (o, up) = (Point3::ORIGIN, Vec3::Z);
        let past = 8e-5;
        for (wall, bounds, told) in [
            ((o, up), vec![side(1.0 - past)], None),
            ((o, up), vec![side(1.0 + past)], Some(true)),
            ((Point3::new(-past, 0.0, 0.0), -Vec3::X), vec![], None),
            ((Point3::new(past, 0.0, 0.0), -Vec3::X), vec![], Some(true)),
        ] {
            let budget = &mut Budget::unlimited();
            let read = walled(&part, wall, &bounds, (1.0, 1e-5), budget, cx);
            assert_eq!(read.ok(), Some(told), "{wall:?}");
        }
    }

    /// Three blocks apart, as one body.
    fn three(cx: &mut Cx<'_>) -> Brep {
        let mut block = |x: f64| {
            let at = Frame::new([x, 0.0, 0.0].into(), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, [1.0; 3].map(mm), cx).unwrap().body
        };
        let [a, b, c] = [0.0, 3.0, 6.0].map(&mut block);
        let two = boolean(&a, &b, BooleanOp::Union, cx).unwrap().body;
        boolean(&two, &c, BooleanOp::Union, cx).unwrap().body
    }

    /// The pieces a wall may take are listed and made one by one, each paid for by the whole body
    /// before it is made: every short grant ends as spent with the pieces it paid for seen, and a
    /// stop asked for at the first piece leaves the second unmade.
    #[test]
    fn each_piece_is_paid_for_by_the_body_it_is_cut_from() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let body = three(&mut plain.cx(&doc));
        let all = body.faces().len() + body.edges().len() + body.vertices().len();
        let (all, regions) = (all as u64, body.regions().len() as u64);
        let ask = |limit: u64, halt: Option<usize>| {
            let (stop, budget) = (Stop::new(), &mut Budget::new(limit));
            let mut seen = 0;
            let lumps = lumps_of(
                &body,
                &mut CapWork {
                    budget,
                    stop: &stop,
                },
            );
            let made = lumps.map_err(Unsplit::from).and_then(|lumps| {
                each_piece(&body, &lumps, (&doc, &stop), budget, |part, _| {
                    assert_eq!(part.faces().len(), 6);
                    seen += 1;
                    if halt == Some(seen) {
                        stop.set();
                    }
                    Ok(())
                })
            });
            (made, seen, budget.used())
        };
        let whole = regions + 3 * all;
        assert!(matches!(ask(whole, None), (Ok(()), 3, used) if used == whole));
        for limit in 0..whole {
            let (short, seen, spent) = ask(limit, None);
            assert!(
                matches!(short, Err(Unsplit::Step(OffsetError::Exhausted))),
                "{limit}"
            );
            assert_eq!(seen as u64, limit.saturating_sub(regions) / all, "{limit}");
            assert!(spent > limit, "{limit}: {spent}");
        }
        let (stopped, seen, spent) = ask(u64::MAX, Some(1));
        assert!(matches!(stopped, Err(Unsplit::Step(OffsetError::Stopped))));
        assert_eq!((seen, spent), (1, regions + all));
    }

    /// Row PF3482: what the second growth and the intersection say is in the cavity's report once,
    /// with two pieces taken as with one, and not at all with none; their work is not added again.
    #[test]
    fn what_the_steps_behind_a_wall_say_is_said_once() {
        use scx_brep::op::{Raise, Warning, WarningKind};
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let body = three(cx);
        let mut takes = Vec::new();
        let lumps: Vec<RegionId> = body.lumps().collect();
        for lump in &lumps[..2] {
            takes.push(body.part(&[*lump], &doc).unwrap().0);
        }
        let mut faces = body.faces().map(|f| Entity::Face(f.id()));
        let mut step = |work: u64| {
            let warning = Warning {
                entity: faces.next().unwrap(),
                kind: WarningKind::Coincident,
            };
            let raise = Raise {
                entity: faces.next().unwrap(),
                before: scx_num::units::Accuracy::ZERO,
                after: scx_num::units::Accuracy::ZERO,
            };
            Report::<Offset>::new(vec![warning], Vec::new(), vec![raise], work)
        };
        let (grown, more) = (step(1_000_000), step(2_000_000));
        let said = grown.clone().then(more.clone());
        assert_eq!((said.warnings.len(), said.raised.len()), (2, 2));
        for count in 0..=2 {
            let made = Done::new(body.clone(), Changes::default(), Report::empty(7));
            let budget = &mut Budget::unlimited();
            let left = less_pieces(made, said.clone(), &takes[..count], budget, cx)
                .ok()
                .unwrap();
            assert_eq!(left.body.lumps().count(), 3 - count);
            let times = usize::from(count > 0);
            let Report {
                warnings,
                raised,
                work,
                ..
            } = left.report;
            for w in &said.warnings {
                assert_eq!(warnings.iter().filter(|x| *x == w).count(), times);
            }
            for r in &said.raised {
                assert_eq!(raised.iter().filter(|x| *x == r).count(), times);
            }
            assert_eq!(work, 7);
        }
    }

    /// Each record of a lump's faces is paid for before it is read, with a look at the stop.
    #[test]
    fn the_records_of_a_lump_are_paid_for() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let body = under_bar(true, cx);
        let gone: Vec<FaceId> = (pockets(&body, &mut Budget::unlimited(), cx)
            .unwrap()
            .unwrap()
            .into_iter())
        .filter(|f| scx_local::delete_picks_alone(&body, &f.faces, cx).is_ok())
        .flat_map(|f| f.faces)
        .collect();
        let whole = scx_local::delete_picks_alone(&body, &gone, cx)
            .unwrap()
            .body;
        let lump = solid_boolean(&whole, &body, BooleanOp::Subtract, cx).unwrap();
        let shut = BTreeSet::new();
        let ask = |limit: u64, stop: &Stop| {
            let budget = &mut Budget::new(limit);
            let work = &mut CapWork { budget, stop };
            let made = records(&lump.body, &lump.changes, &shut, work);
            (made.map(|m| m.len()), work.budget.used())
        };
        let go = Stop::new();
        let (made, all) = ask(u64::MAX, &go);
        assert_eq!(made.unwrap(), lump.body.faces().count());
        for limit in 0..all {
            let (short, spent) = ask(limit, &go);
            assert!(matches!(short, Err(OffsetError::Exhausted)), "{limit}");
            assert_eq!(spent, limit + 1);
        }
        go.set();
        let (stopped, spent) = ask(u64::MAX, &go);
        assert!(matches!(stopped, Err(OffsetError::Stopped)));
        assert_eq!(spent, 0);
    }

    /// A block of 40 x 40 x 20 with a slot 4 wide and 6 deep along y across its top.
    fn slotted(cx: &mut Cx<'_>) -> Brep {
        let mut block = |at: [f64; 3], size: [f64; 3]| {
            let frame = Frame::new(at.into(), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&frame, size.map(mm), cx).unwrap().body
        };
        let (body, slot) = (
            block([0.0; 3], [40.0, 40.0, 20.0]),
            block([18.0, -5.0, 14.0], [4.0, 50.0, 20.0]),
        );
        (boolean(&body, &slot, BooleanOp::Subtract, cx).unwrap()).body
    }

    /// The top pieces of [`slotted`], by id, and the slot's faces.
    fn top_and_slot(body: &Brep) -> ([FaceId; 2], Vec<FaceId>) {
        let up = |f: &Face<'_>| {
            outward_plane(*f).is_some_and(|(at, n)| n.z > 0.9 && (at.z - 20.0).abs() < 1e-9)
        };
        let mut top: Vec<FaceId> = body.faces().filter(up).map(Face::id).collect();
        top.sort_unstable();
        let slot = (body.faces()).filter(|&f| {
            let ends = |u: Vec3| extent_from(f, Point3::ORIGIN, u).unwrap();
            ends(Vec3::X).0 > 17.0 && ends(Vec3::X).1 < 23.0
        });
        (top.try_into().unwrap(), slot.map(Face::id).collect())
    }

    /// Row PF10834: a slot cuts a block's top in two and its filling joins the pieces under one id,
    /// which may be neither piece asked open. The piece asked is remembered, the first by id where
    /// both are, and a refusal names it.
    #[test]
    fn an_opening_the_filling_renames_is_named_as_it_was_asked() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let body = slotted(cx);
        let ([one, two], slot) = top_and_slot(&body);
        let filled = scx_local::delete_picks_alone(&body, &slot, cx).unwrap();
        let gone: BTreeSet<FaceId> = slot.into_iter().collect();
        let mut renamed = 0;
        for (asked, want) in [(vec![one], one), (vec![two], two), (vec![two, one], one)] {
            let opened = asked.into_iter().collect();
            let sides = (Sides::of(&body, &filled.changes, &opened, &gone).ok()).unwrap();
            let kept: Vec<_> = sides.asked.iter().map(|(&f, &was)| (f, was)).collect();
            let &[(now, was)] = kept.as_slice() else {
                panic!("one face: {kept:?}");
            };
            assert_eq!((was, sides.open.contains(&now)), (want, true));
            renamed += usize::from(now != was);
            let lost = |face| {
                OffsetError::Unsupported(OffsetUnsupported::Shell(ShellWhy::OpeningLost { face }))
            };
            assert_eq!(sides.named(lost(now)), lost(want));
        }
        assert!(renamed > 0, "a piece whose id the filling does not keep");
    }

    /// Row PF10834: the look at a lump beside an opening is paid for and looks at the stop, one that
    /// finds nothing too: the lump is the block's slot filled, its caps those of the block's ends
    /// and top, and the mouth's surface one that no wall lies on, or the slot's floor.
    #[test]
    fn a_lump_beside_an_opening_is_paid_for_also_where_no_wall_matches() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let body = slotted(cx);
        let ([one, _], slot) = top_and_slot(&body);
        let floor = (slot.iter().filter_map(|&f| body.face(f)))
            .find(|&f| outward_plane(f).is_some_and(|(_, n)| n.z > 0.9))
            .unwrap();
        let filled = scx_local::delete_picks_alone(&body, &slot, cx)
            .unwrap()
            .body;
        let made = boolean(&filled, &body, BooleanOp::Subtract, cx).unwrap();
        let b = &made.body;
        let asks: Vec<(FaceId, Length)> = b.faces().map(|f| (f.id(), mm(1.0))).collect();
        // Every face of the filled block is past an edge of the mouth.
        let past: Vec<_> = (filled.faces().map(|f| (f.id(), f.bounding_box()))).collect();
        let far = Plane::new(Frame::new([0.0, 0.0, 99.0].into(), Vec3::Z, Vec3::X).unwrap());
        for (on, want) in [
            (Surface::Plane(far), None),
            (floor.surface().clone(), Some(one)),
        ] {
            let mouth = Mouth {
                face: one,
                on,
                past: past.clone(),
            };
            let all = &mut CapWork {
                budget: &mut Budget::unlimited(),
                stop: &Stop::new(),
            };
            let came = records(b, &made.changes, &BTreeSet::new(), all).unwrap();
            let look = |limit: u64, stop: &Stop| {
                let budget = &mut Budget::new(limit);
                let work = &mut CapWork { budget, stop };
                let got = under_opening(slice::from_ref(&mouth), &came, (b, &asks, b), work);
                (got, work.budget.used())
            };
            let go = Stop::new();
            let (got, used) = look(u64::MAX, &go);
            assert_eq!(got.unwrap(), want);
            assert_eq!(look(used, &go).0.unwrap(), want);
            for limit in 0..used {
                assert!(
                    matches!(look(limit, &go).0, Err(OffsetError::Exhausted)),
                    "{limit}"
                );
            }
            // The matching alone: each wall it passes costs a unit, and it looks at the stop.
            let own = |f: &Face<'_>| {
                let from = made.changes.faces.origins(f.id());
                from.is_some_and(|o| o.iter().any(|o| matches!(o, Origin::Operand(..))))
            };
            let walls: Vec<_> = (b.faces().filter(own))
                .map(|f| (f.surface(), f.bounding_box().unwrap()))
                .collect();
            assert_eq!(walls.len(), 3, "the slot's floor and walls");
            let stop = Stop::new();
            let run = |limit: u64, stop: &Stop| {
                let budget = &mut Budget::new(limit);
                let work = &mut CapWork { budget, stop };
                let got = on_one_surface(&[&mouth, &mouth], &walls, b.resolution(), work);
                (got, work.budget.used())
            };
            let (got, used) = run(u64::MAX, &stop);
            assert_eq!(got.unwrap(), want);
            assert!(if want.is_some() { used <= 3 } else { used == 6 }, "{used}");
            assert!(matches!(
                run(used - 1, &stop).0,
                Err(OffsetError::Exhausted)
            ));
            stop.set();
            assert!(matches!(run(u64::MAX, &stop).0, Err(OffsetError::Stopped)));
        }
    }

    /// Row PF10834: an edge proved smooth or convex is none a cap may grow past, a concave one is;
    /// each is paid for, on the budget given.
    #[test]
    fn a_smooth_edge_of_an_opening_is_no_mouth() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mut block = |at: [f64; 3], size: [f64; 3]| {
            let frame = Frame::new(at.into(), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&frame, size.map(mm), cx).unwrap().body
        };
        let (base, boss) = (
            block([0.0; 3], [40.0, 40.0, 20.0]),
            block([10.0, 10.0, 20.0], [20.0, 20.0, 9.0]),
        );
        // A side that runs on smooth into a round end.
        let round = {
            let frame = Frame::new([40.0, 20.0, 0.0].into(), Vec3::Z, Vec3::X).unwrap();
            scx_make::cylinder(&frame, mm(20.0), mm(20.0), cx)
                .unwrap()
                .body
        };
        let slab = boolean(&base, &round, BooleanOp::Union, cx).unwrap().body;
        let stepped = boolean(&base, &boss, BooleanOp::Union, cx).unwrap().body;
        let facing = |body: &Brep, u: Vec3, high: f64| {
            (body.faces())
                .find(|&f| {
                    outward_plane(f).is_some_and(|(at, n)| {
                        n.dot(u) > 0.9 && ((at - Point3::ORIGIN).dot(u) - high).abs() < 1e-9
                    })
                })
                .unwrap()
                .id()
        };
        let side = facing(&slab, Vec3::Y, 40.0);
        let top = facing(&stepped, Vec3::Z, 20.0);
        for (body, open, want) in [(&slab, side, 0), (&stepped, top, 4)] {
            let sides = Sides {
                ellipses: false,
                open: [open].into(),
                asked: [(open, open)].into(),
                closed: Vec::new(),
            };
            let read = |limit: u64, stop: &Stop| {
                let budget = &mut Budget::new(limit);
                let work = &mut CapWork { budget, stop };
                let got = mouths(body, &sides, work);
                (
                    got.map(|m| m.iter().map(|m| m.past.len()).sum::<usize>()),
                    work.budget.used(),
                )
            };
            let (go, stop) = (Stop::new(), Stop::new());
            let (got, used) = read(u64::MAX, &go);
            assert_eq!(got.unwrap(), want);
            assert_eq!(read(used, &go).0.unwrap(), want);
            assert!(matches!(read(used - 1, &go).0, Err(OffsetError::Exhausted)));
            stop.set();
            assert!(matches!(read(u64::MAX, &stop).0, Err(OffsetError::Stopped)));
        }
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
            ellipses: false,
            asked: BTreeMap::new(),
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
                ellipses: false,
                asked: BTreeMap::new(),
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
            let got =
                bores_meet(&body, &BTreeSet::new(), -2.0, &mut Budget::unlimited(), cx).unwrap();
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
            let got = breaks_out(&body, &none, -1.0, &mut Budget::unlimited(), cx).unwrap();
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
            assert!(!breaks_out(&body, opened, -1.0, &mut Budget::unlimited(), cx).unwrap());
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
            assert!(
                !bores_meet(&cut, &none, -2.0, &mut Budget::unlimited(), cx).unwrap(),
                "{corner:?}"
            );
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
                let found = pockets(&body, &mut Budget::unlimited(), cx)
                    .unwrap()
                    .unwrap();
                let sizes: Vec<_> = found.iter().map(|f| (f.faces.len(), f.through)).collect();
                assert_eq!(sizes, [(2, false); 2], "{bores:?}");
                assert!(
                    bores_meet(&body, &none, -2.0, &mut Budget::unlimited(), cx).unwrap(),
                    "{bores:?}"
                );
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
                let found = pockets(&body, &mut Budget::unlimited(), cx)
                    .unwrap()
                    .unwrap();
                let mut sizes: Vec<_> = found.iter().map(|f| (f.faces.len(), f.through)).collect();
                sizes.sort_unstable();
                assert_eq!(sizes, [(1, true), (2, false)], "{bores:?}");
                assert!(
                    bores_meet(&body, &BTreeSet::new(), -2.0, &mut Budget::unlimited(), cx)
                        .unwrap(),
                    "{bores:?}"
                );
            }
        }
    }

    /// Twice the holes that touch in a row take twice the work to read as pockets, the touches parted
    /// once before it.
    #[test]
    fn a_row_of_touching_pockets_is_read_in_work_that_grows_with_it() {
        let doc = Document::default();
        let took = [6, 12, 24].map(|n: u32| {
            let at = Point2::new;
            let w = 6.0 + 10.0 * f64::from(n);
            let q = [at(0.0, 0.0), at(w, 0.0), at(w, 24.0), at(0.0, 24.0)];
            let outer = (0..4)
                .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
                .collect();
            let hole = |i| {
                let c = at(8.0 + 10.0 * f64::from(i), 12.0);
                vec![Segment::circle(c, 5.0, Sense::Forward)]
            };
            let holes: Vec<_> = (0..n).map(hole).collect();
            let drawn = Region::drawn(outer, holes, doc.resolution()).unwrap();
            let span = Span::new(mm(0.0), mm(9.0));
            let cx = &mut PlainCx::new();
            let on = &Frame::WORLD;
            let made = scx_make::extrude_drawn_arcs_joined(&drawn, on, span, &mut cx.cx(&doc));
            let body = made.unwrap().body;
            let look = &mut Budget::unlimited();
            let read = touching(&body, &BTreeSet::new(), -1.0, look, &cx.cx(&doc)).unwrap();
            assert_eq!(read.unwrap().found.unwrap().len(), n as usize);
            let whole = look.used();
            let part = &mut Budget::unlimited();
            assert!(
                scx_local::touches_apart(&body, part, &cx.cx(&doc))
                    .unwrap()
                    .is_some()
            );
            for grant in [0, whole / 3, whole / 2, whole - 1] {
                let look = &mut Budget::new(grant);
                let read = touching(&body, &BTreeSet::new(), -1.0, look, &cx.cx(&doc));
                assert!(matches!(read, Err(OffsetError::Exhausted)), "{grant}");
            }
            whole - part.used()
        });
        for w in took.windows(2) {
            assert!(10 * w[1] <= 21 * w[0], "{took:?}");
        }
    }

    /// Which way a loop runs is paid by what its trims store and by each part of them enclosed: a long
    /// one costs more, and a short grant or a stop ends the reading as such.
    #[test]
    fn a_long_trim_of_a_loop_is_paid() {
        let doc = Document::default();
        let cx = &mut PlainCx::new();
        let block = scx_make::block(&Frame::WORLD, [40.0, 30.0, 20.0].map(mm), &mut cx.cx(&doc));
        let body = block.unwrap().body;
        let face = body.faces().next().unwrap();
        let took = [64, 256, 1024].map(|spans: u32| {
            let mut lp = face.record().loops[0].clone();
            let UseGeom::Pcurve { curve, interval } = &lp.uses[0].geom else {
                panic!("{:?}", lp.uses[0].geom);
            };
            let (from, over) = (interval.min(), interval.length());
            let at = |i: u32| from + over * f64::from(i) / f64::from(spans);
            let knots = [
                vec![from],
                (0..=spans).map(at).collect(),
                vec![interval.max()],
            ]
            .concat();
            let points = (0..=spans).map(|i| curve.point(at(i))).map(|p| [p.x, p.y]);
            let knots = KnotVector::new(1, knots).unwrap();
            let long = NurbsCurve::new(knots, points.collect(), None).unwrap();
            let interval = *interval;
            let curve = Curve2::Nurbs(long.into());
            lp.uses[0].geom = UseGeom::Pcurve { curve, interval };
            let read = |grant: u64, stop: &Stop| {
                let budget = &mut Budget::new(grant);
                let said = runs_outer(&lp, face.surface(), &mut work_of(budget, stop));
                (said, budget.used())
            };
            let (said, took) = read(u64::MAX, &Stop::new());
            assert_eq!(said.unwrap(), Some(true));
            for grant in [0, u64::from(spans), took - 1] {
                let (said, _) = read(grant, &Stop::new());
                assert!(
                    matches!(said, Err(OffsetError::Exhausted)),
                    "{grant} of {took}"
                );
            }
            let stop = Stop::new();
            stop.set();
            assert!(matches!(read(u64::MAX, &stop).0, Err(OffsetError::Stopped)));
            took
        });
        assert!(took.windows(2).all(|w| 3 * w[0] <= w[1]), "{took:?}");
    }
}
