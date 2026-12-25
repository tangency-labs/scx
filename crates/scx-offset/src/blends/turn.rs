// Written for solidcorex. Apache-2.0.
//! Prepare one selection and require every carried blend on the new supports.
use super::{
    AskSize, BlendWhy, Brep, Carried, Cx, Done, EdgeShape, FaceId, Length, Moves, OffsetError,
    Picks, Section, Surface, found, rebuild, unsupported,
};
use scx_blend::MixedPatch;
use scx_curve::Curve;
use scx_local::Offsetting;

pub(super) mod mixed;
mod stop;

/// A fixed selection during a drag. The original body stays borrowed by
/// the caller, so this cannot be reused with a different set of faces.
#[derive(Debug)]
pub(crate) struct Turn {
    carried: Vec<Carried>,
    sharp: Done<scx_local::Deleted>,
    corner: Option<mixed::Corner>,
}

/// The blends that follow a move of `faces`, taken off. A net round beside them that is not
/// among those is refused by name: as an ordinary face it would stay where it is. With geometry
/// promotion off no net is read as a round, and that plain cut is the answer (row `PF8350`).
pub(crate) fn prepare_turn(
    body: &Brep,
    faces: &[FaceId],
    chamfers: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Option<Turn>, OffsetError> {
    let mut budget = cx.budget();
    let turn = cx.metered(&mut budget, |cx| take_off(body, faces, chamfers, cx))?;
    let carried = turn.as_ref().map_or(&[][..], |t| &t.carried);
    if cx.promotes() {
        cx.metered(&mut budget, |cx| all_read(body, faces, carried, cx))?;
    }
    Ok(turn)
}

/// Refuse a net beside one of `faces` that is no blend of `carried` and runs on smoothly both
/// into that face and into another, the two not smooth with each other
/// ([`BlendWhy::Unread`]). Where they are, the net and the other are pieces of one wall that
/// the moved face all but touches: a flat just inside a bar.
///
/// Two faces with no shared edge are never read as smooth, so the middle one of three smooth
/// strips of one wall is refused too, though it is no round.
///
/// perf: the tangency proofs of each net beside a moved face that is not carried.
pub(super) fn all_read(
    body: &Brep,
    faces: &[FaceId],
    carried: &[Carried],
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    use std::collections::BTreeSet;
    let beside = |id: FaceId| -> BTreeSet<FaceId> {
        body.face(id)
            .into_iter()
            .flat_map(|f| f.uses().flat_map(|u| u.edge().fins()))
            .map(|n| n.face)
            .filter(|&n| n != id)
            .collect()
    };
    let near: BTreeSet<_> = faces.iter().flat_map(|&id| beside(id)).collect();
    let mut budget = cx.budget();
    let mut smooth = |a, b| {
        cx.metered(&mut budget, |cx| {
            scx_local::blend::smooth_between(body, a, b, cx)
        })
        .map_err(OffsetError::Local)
    };
    for net in near {
        if faces.contains(&net)
            || carried.iter().any(|c| c.face == net)
            || !body
                .face(net)
                .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
        {
            continue;
        }
        let peers = beside(net);
        for &moved in peers.iter().filter(|p| faces.contains(p)) {
            if !smooth(net, moved)? {
                continue;
            }
            for &other in peers.iter().filter(|&&p| p != moved) {
                if smooth(net, other)? && !smooth(moved, other)? {
                    return Err(unsupported(net, BlendWhy::Unread));
                }
            }
        }
    }
    Ok(())
}

fn take_off(
    body: &Brep,
    faces: &[FaceId],
    chamfers: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Option<Turn>, OffsetError> {
    let mark = cx.scratch.owed_mark();
    let asks: Vec<_> = faces.iter().map(|&id| (id, Length::ZERO)).collect();
    let mut budget = cx.budget();
    let picks = if chamfers.is_empty() {
        mixed::candidate(body, faces)
    } else {
        Picks::Not
    };
    let mut carried = cx.metered(&mut budget, |cx| {
        found(
            body,
            &asks,
            Moves::Turned,
            (picks, &std::collections::BTreeSet::new()),
            cx,
        )
    })?;
    for &id in chamfers {
        if faces.contains(&id) || carried.iter().any(|c| c.face == id) {
            return Err(unsupported(id, BlendWhy::Supports));
        }
        carried.push(bevel(body, id, faces).ok_or_else(|| unsupported(id, BlendWhy::Size))?);
    }
    if let Picks::Corner { round, .. } = picks
        && !carried.iter().any(|r| r.face == round)
    {
        return Err(unsupported(round, BlendWhy::NotExact));
    }
    if carried.is_empty() {
        return Ok(None);
    }
    if chamfers.is_empty()
        && let Some(mut turn) = mixed::prepare(body, faces, &carried, cx, &mut budget)?
    {
        turn.sharp.settle(cx.scratch, mark);
        return Ok(Some(turn));
    }
    if let Picks::Corner { patch, .. } = picks {
        return Err(unsupported(patch, BlendWhy::Chain));
    }
    stop::collect_ends(body, faces, &mut carried);
    let stop::Layers {
        outer,
        middle,
        inner,
    } = stop::layers(body, &carried)?;
    // The end triangles of nested bevels stay until their own layer.
    // Refuse an explicitly picked triangle before any layer is removed.
    let between = with_ends(body, &middle, faces)?;
    let inside = with_ends(body, &inner, faces)?;
    if let Some(&end) = between.iter().find(|id| inside.contains(id)) {
        return Err(unsupported(end, BlendWhy::Supports));
    }
    let mut gone = swept_ends(body, &outer);
    stop::include(body, &outer, faces, &mut gone)?;
    // The upright round of two that meet runs up to the cap and the rim round ends on it: the
    // flat's own move would swap which of them passes the other, and is not built (row PF7933).
    let swaps = |b: &Brep, rounds: &[Carried], gone: &[FaceId]| {
        meeting_rounds(b, rounds, gone)
            .filter(|&(_, _, flat, over)| !over && faces.contains(&flat))
            .map_or(Ok(()), |(_, side, ..)| {
                Err(unsupported(side, BlendWhy::Chain))
            })
    };
    swaps(body, &outer, &gone)?;
    let mut remove = |b: &Brep, ids: &[FaceId]| {
        crate::direct::stage(
            cx,
            &mut budget,
            |cx| scx_local::delete_faces(b, ids, cx).map_err(OffsetError::Local),
            |d| Some(&d.report),
        )
    };
    let mut sharp = peel(body, &outer, &gone, &mut remove)?;
    // Under a chamfer they are the next layer, and read once it is off.
    if middle.is_empty() {
        swaps(&sharp.body, &inner, &inside)?;
    } else {
        swaps(&sharp.body, &middle, &between)?;
        if inner.len() == 2 {
            let bare = remove(&sharp.body, &between)?;
            swaps(&bare.body, &inner, &inside)?;
        }
    }
    // A square end can hide a round on a split tangent rail. With
    // a bevel under another blend the rail is still split after
    // the first removal. Read it on the stock below that bevel.
    if let [bevel] = inner.as_ref()
        && middle.is_empty()
        && inside.len() > 1
    {
        let mut layer = vec![bevel.clone()];
        let bare = remove(&sharp.body, &inside)?;
        cx.metered(&mut budget, |cx| {
            stop::uncover(&sharp.body, &bare.body, &mut layer, &asks, cx)
        })?;
        if layer.len() == 2 {
            carried.push(layer.remove(0));
        }
    }
    if gone.len() > 1 {
        cx.metered(&mut budget, |cx| {
            stop::uncover(body, &sharp.body, &mut carried, &asks, cx)
        })?;
    }
    sharp.settle(cx.scratch, mark);
    Ok(Some(Turn {
        carried,
        sharp,
        corner: None,
    }))
}

// The faces that come off with a layer: its own, and the triangles its bevels end on.
fn with_ends(body: &Brep, layer: &[Carried], picks: &[FaceId]) -> Result<Vec<FaceId>, OffsetError> {
    let mut ids = layer.iter().map(|c| c.face).collect();
    stop::include(body, layer, picks, &mut ids)?;
    Ok(ids)
}

// One layer of rounds taken off: `gone` together, or two that meet one after the other.
fn peel(
    body: &Brep,
    layer: &[Carried],
    gone: &[FaceId],
    mut remove: impl FnMut(&Brep, &[FaceId]) -> Result<Done<scx_local::Deleted>, OffsetError>,
) -> Result<Done<scx_local::Deleted>, OffsetError> {
    let Some((rim, side, ..)) = meeting_rounds(body, layer, gone) else {
        return remove(body, gone);
    };
    let first = remove(body, &[rim])?;
    let kept = first.changes.faces.kept(side);
    let [next] = kept.as_slice() else {
        return Err(unsupported(side, BlendWhy::Supports));
    };
    let second = remove(&first.body, &[*next])?;
    Ok(first.then(second))
}

// One layer taken off, `step` done on what is under it, and the layer put back.
fn strip<K>(
    stock: &Brep,
    layer: &[Carried],
    gone: &[FaceId],
    cx: &mut Cx<'_>,
    step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Option<Done<K>>, OffsetError>,
) -> Result<Done<K>, OffsetError> {
    let mark = cx.scratch.owed_mark();
    let off = peel(stock, layer, gone, |b, ids| {
        scx_local::delete_faces(b, ids, cx).map_err(OffsetError::Local)
    })?;
    let laid = (&[][..], Offsetting::Faces, MixedPatch::Current);
    let mut done = rebuild(stock, layer, off.kind(), laid, cx, step)?;
    done.settle(cx.scratch, mark);
    Ok(done)
}

// A rim round running into a round along the flat of a cylinder.
// Taken together their boundary has five runs (the flat occurs twice).
// Taking off the rim first leaves the upright round alone between its
// supports and the cap. Each removal can then extend the original supports.
// Gives the rim round, the upright round, the flat, and whether the rim runs on over the
// upright round's end rather than end on it.
fn meeting_rounds(
    body: &Brep,
    outer: &[Carried],
    gone: &[FaceId],
) -> Option<(FaceId, FaceId, FaceId, bool)> {
    let [a, b] = outer else { return None };
    if gone.len() != 2
        || !a.linked
        || !b.linked
        || !gone.contains(&a.face)
        || !gone.contains(&b.face)
    {
        return None;
    }
    let (AskSize::Radius(r), AskSize::Radius(s)) = (&a.size, &b.size) else {
        return None;
    };
    if r != s {
        return None;
    }
    let (rim, side) = if matches!(body.face(a.face)?.surface(), Surface::Torus(_)) {
        (a, b)
    } else {
        (b, a)
    };
    let Surface::Torus(t) = body.face(rim.face)?.surface() else {
        return None;
    };
    if t.major() <= t.minor() || !matches!(body.face(side.face)?.surface(), Surface::Cylinder(_)) {
        return None;
    }
    let supports = |c: &Carried| {
        let [x, y] = c.supports;
        match (body.face(x)?.surface(), body.face(y)?.surface()) {
            (Surface::Cylinder(_), Surface::Plane(_)) => Some((x, y)),
            (Surface::Plane(_), Surface::Cylinder(_)) => Some((y, x)),
            _ => None,
        }
    };
    let (wall, cap) = supports(rim)?;
    let (shared, flat) = supports(side)?;
    if wall != shared || cap == flat {
        return None;
    }
    // Match the openings by incidence, independently of sense and loop start.
    let neighbours = |id| {
        let f = body.face(id)?;
        if f.loops().len() != 1 {
            return None;
        }
        f.uses()
            .map(|u| {
                let e = u.edge();
                if e.fins().len() != 2 {
                    return None;
                }
                Some(e.fins().find(|k| k.face != id)?.face)
            })
            .collect::<Option<Vec<_>>>()
    };
    let stop = neighbours(side.face)?
        .into_iter()
        .find(|id| ![wall, cap, flat, rim.face].contains(id))?;
    if !matches!(body.face(stop)?.surface(), Surface::Plane(_)) {
        return None;
    }
    let bounded = |id, mut by: Vec<FaceId>| {
        let mut around = neighbours(id)?;
        around.sort_unstable();
        by.sort_unstable();
        Some(around == by)
    };
    // Where the wall meets the flat at a blunt angle the rim runs on over the upright's end to
    // the flat. Where the flat passes the axis, or nearly, the angle is sharp: the upright runs
    // up to the cap and the rim ends on it.
    let over = bounded(rim.face, vec![wall, cap, flat, flat, side.face])?
        && bounded(side.face, vec![wall, flat, rim.face, stop])?;
    let under = bounded(rim.face, vec![wall, cap, flat, side.face])?
        && bounded(side.face, vec![wall, flat, rim.face, stop, cap])?;
    if !over && !under {
        return None;
    }
    Some((rim.face, side.face, flat, over))
}

// A swept corner can end both neighbouring cylinders at a single point.
// The horn between them is not itself a two-support round. Remove it with
// those rounds only if both are carried around the very same planar cap.
fn swept_ends(body: &Brep, carried: &[Carried]) -> Vec<FaceId> {
    use std::collections::{BTreeMap, BTreeSet};
    let faces: BTreeMap<_, _> = carried.iter().map(|c| (c.face, c)).collect();
    let mut gone: BTreeSet<_> = faces.keys().copied().collect();
    for c in carried {
        let Some(f) = body.face(c.face) else { continue };
        let Surface::Cylinder(side) = f.surface() else {
            continue;
        };
        for u in f.uses() {
            for fin in u.edge().fins() {
                if gone.contains(&fin.face) {
                    continue;
                }
                let Some(corner) = body.face(fin.face) else {
                    continue;
                };
                let Surface::Torus(t) = corner.surface() else {
                    continue;
                };
                if t.major() != t.minor() || t.minor() != side.radius() || t.pole().is_none() {
                    continue;
                }
                let peers: BTreeSet<_> = corner
                    .uses()
                    .flat_map(|u| u.edge().fins())
                    .map(|other| other.face)
                    .filter(|&id| id != fin.face)
                    .collect();
                if peers.len() != 3 || !peers.contains(&c.face) {
                    continue;
                }
                for &cap in &c.supports {
                    if !peers.contains(&cap)
                        || !body
                            .face(cap)
                            .is_some_and(|p| matches!(p.surface(), Surface::Plane(_)))
                    {
                        continue;
                    }
                    let paired = peers.iter().any(|&id| {
                        id != c.face
                            && id != cap
                            && faces.get(&id).is_some_and(|other| other.supports.contains(&cap))
                            && body.face(id).is_some_and(|g| {
                                matches!(g.surface(), Surface::Cylinder(s) if s.radius() == side.radius())
                            })
                    });
                    if paired {
                        gone.insert(fin.face);
                    }
                }
            }
        }
    }
    gone.into_iter().collect()
}

impl Turn {
    // A seam between two rounds on a plane can be a mitre or
    // the continuation of a single rolling radius. At a continuation
    // the other two supports meet tangentially at the foot of the
    // seam. Test those supports: after the first tilt the turn itself
    // can be a procedural blend rather than a torus.
    pub(crate) fn set_radii(
        &mut self,
        body: &Brep,
        mut radii: std::collections::BTreeMap<FaceId, Length>,
        budget: &mut scx_num::budget::Budget,
        stop: &scx_num::budget::Stop,
    ) -> Result<(), OffsetError> {
        if radii.is_empty() {
            return Ok(());
        }
        let by_face: std::collections::BTreeMap<_, _> =
            self.carried.iter().map(|c| (c.face, c)).collect();
        let mut pending: Vec<_> = radii.iter().map(|(&id, &r)| (id, r)).collect();
        while let Some((id, radius)) = pending.pop() {
            let bad = || unsupported(id, BlendWhy::Chain);
            let c = by_face.get(&id).ok_or_else(bad)?;
            let AskSize::Radius(old) = c.size else {
                return Err(bad());
            };
            if old == radius || !c.linked || c.section != Section::Circle {
                continue;
            }
            for u in body.face(id).ok_or_else(bad)?.uses() {
                for fin in u.edge().fins() {
                    let Some(next) = by_face.get(&fin.face) else {
                        continue;
                    };
                    if id == fin.face
                        || !next.linked
                        || next.section != c.section
                        || next.size != c.size
                    {
                        continue;
                    }
                    if radii.get(&fin.face) == Some(&radius) {
                        continue;
                    }
                    if !continues(body, c, next, u.edge().ends(), budget, stop)? {
                        continue;
                    }
                    if radii.insert(fin.face, radius).is_some() {
                        return Err(bad());
                    }
                    pending.push((fin.face, radius));
                }
            }
        }
        for c in &mut self.carried {
            if let Some(&radius) = radii.get(&c.face) {
                // Keep the mitre even if the new size joins another group.
                c.linked = true;
                c.size = AskSize::Radius(radius);
            }
        }
        Ok(())
    }

    pub(crate) fn apply(
        &self,
        body: &Brep,
        cx: &mut Cx<'_>,
        step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<scx_local::Moved>, OffsetError>,
    ) -> Result<Done<scx_local::Moved>, OffsetError> {
        move_turn(
            body,
            &self.carried,
            self.sharp.clone(),
            self.corner,
            cx,
            step,
        )
    }

    pub(crate) fn once(
        self,
        body: &Brep,
        cx: &mut Cx<'_>,
        step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<scx_local::Moved>, OffsetError>,
    ) -> Result<Done<scx_local::Moved>, OffsetError> {
        move_turn(body, &self.carried, self.sharp, self.corner, cx, step)
    }
}

fn continues(
    body: &Brep,
    a: &Carried,
    b: &Carried,
    ends: [scx_brep::VertexId; 2],
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, OffsetError> {
    use scx_bodyq::{BodyqError, Tangency, tangent_all_along};
    let Some(&common) = a.supports.iter().find(|p| b.supports.contains(p)) else {
        return Ok(false);
    };
    if !matches!(
        body.face(common).map(scx_brep::Face::surface),
        Some(Surface::Plane(_))
    ) {
        return Ok(false);
    }
    let other = |c: &Carried| c.supports.into_iter().find(|p| *p != common);
    let (Some(x), Some(y)) = (other(a), other(b)) else {
        return Ok(false);
    };
    if x == y {
        return Ok(false);
    }
    let Some(side) = body.face(x) else {
        return Ok(false);
    };
    for u in side.uses() {
        let edge = u.edge();
        if !edge.ends().iter().any(|v| ends.contains(v)) || !edge.fins().any(|f| f.face == y) {
            continue;
        }
        match tangent_all_along(body, edge.id(), scx_local::TANGENT_ANGLE, budget, stop) {
            Ok(Tangency::Tangent { .. }) => return Ok(true),
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            _ => {}
        }
    }
    Ok(false)
}

fn move_turn(
    body: &Brep,
    carried: &[Carried],
    sharp: Done<scx_local::Deleted>,
    corner: Option<mixed::Corner>,
    cx: &mut Cx<'_>,
    step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<scx_local::Moved>, OffsetError>,
) -> Result<Done<scx_local::Moved>, OffsetError> {
    let patch = corner.map(|c| c.patch);
    let mut out = apply_turn(
        body,
        carried,
        sharp.kind(),
        (patch.as_slice(), MixedPatch::Current),
        cx,
        |b, cx| step(b, cx).map(Some),
    )?;
    if let Some(c) = corner {
        c.restore(&mut out)
            .ok_or_else(|| unsupported(c.patch, BlendWhy::Supports))?;
    }
    Ok(out)
}

/// A valid sharp crease is still a failed direct edit. Require the
/// descendants on *both* supports, including after a change of topology.
fn apply_turn<K>(
    body: &Brep,
    carried: &[Carried],
    sharp: Done<K>,
    (bridges, mixed_patch): (&[FaceId], MixedPatch),
    cx: &mut Cx<'_>,
    step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Option<Done<K>>, OffsetError>,
) -> Result<Done<K>, OffsetError> {
    let stop::Layers {
        outer,
        middle,
        inner,
    } = stop::layers(body, carried)?;
    let laid = (bridges, Offsetting::Faces, mixed_patch);
    let mut out = rebuild(body, &outer, sharp, laid, cx, |stock, cx| {
        if inner.is_empty() {
            return step(stock, cx);
        }
        // Recognize stops on the original body, just as restore does.
        // Removing an outer blend can change the shape of a neighbour.
        // perf: each layer is a removal of its own. Where the walls are nets its cut can take
        // minutes in scx-boolean's edge and face contacts: seen on a block with four blends
        // in a chain, an edit that was refused at once while the bevel's size was misread.
        let inside = with_ends(body, &inner, &[])?;
        if middle.is_empty() {
            return strip(stock, &inner, &inside, cx, step).map(Some);
        }
        let between = with_ends(body, &middle, &[])?;
        strip(stock, &middle, &between, cx, |base, cx| {
            strip(base, &inner, &inside, cx, step).map(Some)
        })
        .map(Some)
    })?;
    for c in carried {
        stop::restore(body, c, &mut out)?;
        let mut found = false;
        for id in out.changes.faces.kept(c.face) {
            let Some(face) = out.body.face(id) else {
                continue;
            };
            for support in c.supports {
                let peers = out.changes.faces.kept(support);
                if !face.uses().any(|u| {
                    u.edge()
                        .fins()
                        .any(|n| n.face != id && peers.contains(&n.face))
                }) {
                    return Err(unsupported(c.face, BlendWhy::Supports));
                }
            }
            found = true;
        }
        if !found {
            return Err(unsupported(c.face, BlendWhy::NoEdge));
        }
    }
    Ok(out)
}

/// A flat face has no intrinsic chamfer tag. When named, read a pair
/// of parallel straight rails. The distance from one to the opposite
/// plane divided by the sine of the wedge angle is its setback.
fn bevel(body: &Brep, id: FaceId, picks: &[FaceId]) -> Option<Carried> {
    let f = body.face(id)?;
    if !matches!(f.surface(), Surface::Plane(_)) || f.loops().count() != 1 {
        return None;
    }
    let rails: Vec<_> = f
        .uses()
        .filter_map(|u| {
            let e = u.edge();
            let EdgeShape::Curve {
                curve: Curve::Line(line),
                interval,
            } = e.shape()
            else {
                return None;
            };
            let other = e.fins().find(|n| n.face != id)?.face;
            let Surface::Plane(p) = body.face(other)?.surface() else {
                return None;
            };
            // The stored vertex can be off the exact line by its
            // recorded accuracy, especially at a tangential contact.
            // Read both direction and setback on the straight rail.
            Some((
                other,
                p.frame(),
                line.point(interval.mid()),
                line.direction().normalized()?.as_vec(),
            ))
        })
        .collect();
    let mut result = None;
    for &(a, p, x, u) in &rails {
        if !picks.contains(&a) {
            continue;
        }
        for &(b, q, y, v) in &rails {
            if a == b
                || (picks.contains(&b) && a > b)
                || u.cross(v).length() > scx_local::TANGENT_ANGLE
            {
                continue;
            }
            let n = p.z().as_vec();
            let m = q.z().as_vec();
            let sine = n.cross(m).length();
            if sine <= scx_local::TANGENT_ANGLE {
                continue;
            }
            let left = (x - q.origin()).dot(m).abs() / sine;
            let right = (y - p.origin()).dot(n).abs() / sine;
            let tol = body.resolution().zone().mm();
            if left <= tol || (left - right).abs() > tol {
                continue;
            }
            if result.is_some() {
                return None;
            }
            result = Some(Carried {
                face: id,
                supports: [a, b],
                size: AskSize::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(left))),
                section: Section::Chord,
                route: super::Route::Reblend,
                linked: false,
                picked: false,
                stretches: None,
            });
        }
    }
    result
}

// A complete upright round between two rims has two planar side rails
// and one return patch at each end. Only take this path for an exact
// selection. A neighbouring patch must not stand in for a missing end.
fn upright(body: &Brep, faces: &[FaceId]) -> Option<(FaceId, [FaceId; 2])> {
    use std::collections::BTreeSet;
    let [_, _, _] = faces else { return None };
    let mut walls = faces.iter().copied().filter(|&id| {
        body.face(id)
            .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_)))
    });
    let wall = walls.next()?;
    if walls.next().is_some() {
        return None;
    }
    let adjacent = |id| {
        Some(
            body.face(id)?
                .uses()
                .flat_map(|u| u.edge().fins())
                .map(|n| n.face)
                .filter(|&n| n != id)
                .collect::<BTreeSet<_>>(),
        )
    };
    let planar = |&id: &FaceId| {
        body.face(id)
            .is_some_and(|p| matches!(p.surface(), Surface::Plane(_)))
    };
    let sides = adjacent(wall)?;
    if sides.len() != 4 || sides.iter().copied().filter(planar).count() != 2 {
        return None;
    }
    let mut caps = BTreeSet::new();
    for &end in faces.iter().filter(|&&id| id != wall) {
        if !sides.contains(&end)
            || !matches!(
                body.face(end)?.surface(),
                Surface::Torus(_) | Surface::Procedural(_)
            )
        {
            return None;
        }
        let mut planes = adjacent(end)?.into_iter().filter(planar);
        let cap = planes.next()?;
        if planes.next().is_some() || !caps.insert(cap) {
            return None;
        }
    }
    Some((wall, [*caps.first()?, *caps.last()?]))
}

pub(crate) fn heal(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<scx_local::Deleted>, OffsetError> {
    let Some((wall, caps)) = upright(body, faces) else {
        return scx_local::delete_faces(body, faces, cx).map_err(OffsetError::Local);
    };
    let lost = || unsupported(wall, BlendWhy::Supports);
    let mut budget = cx.budget();
    let mut turn = cx
        .metered(&mut budget, |cx| take_off(body, &caps, &[], cx))?
        .ok_or_else(lost)?;
    // The rims must be off already. Where a blend stands on one of them
    // only that blend is, and the heal below would meet the round itself.
    if !stop::layers(body, &turn.carried)?.inner.is_empty() {
        return Err(unsupported(wall, BlendWhy::Chain));
    }
    let mut patches = Vec::new();
    for &cap in &caps {
        let mut ends = turn
            .carried
            .iter()
            .filter(|c| c.supports.contains(&wall) && c.supports.contains(&cap));
        let end = ends.next().ok_or_else(lost)?;
        if ends.next().is_some()
            || !faces.contains(&end.face)
            || end.section != Section::Circle
            || !matches!(end.size, AskSize::Radius(_))
        {
            return Err(lost());
        }
        patches.push(end.face);
    }
    // Both patches have already gone with their rims. The upright
    // now ends on planes and the local heal can extend the side walls.
    turn.carried.retain(|c| !patches.contains(&c.face));
    let mapped = turn.sharp.changes.faces.kept(wall);
    let [pick] = mapped.as_slice() else {
        return Err(lost());
    };
    let deleted = crate::direct::stage(
        cx,
        &mut budget,
        |cx| scx_local::delete_faces(&turn.sharp.body, &[*pick], cx).map_err(OffsetError::Local),
        |d| Some(&d.report),
    )?;
    let sharp = turn.sharp.then(deleted);
    cx.metered(&mut budget, |cx| {
        apply_turn(
            body,
            &turn.carried,
            sharp,
            (&patches, MixedPatch::Current),
            cx,
            |_, _| Ok(None),
        )
    })
}
