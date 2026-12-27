// Written for solidcorex. Apache-2.0.
//! Prepare one selection and require every carried blend on the new supports.
use super::{
    AskSize, BlendWhy, Brep, Carried, Cx, Done, EdgeShape, FaceId, Length, Moves, OffsetError,
    Picks, Section, Surface, flat_end, found, rebuild, unsupported,
};
use crate::read_nets::OwnSurfaces;
use scx_blend::MixedPatch;
use scx_curve::Curve;
use scx_local::{LocalError, Offsetting};

mod end_bevel;
pub(super) mod mixed;
mod reclip;
mod stop;
pub(crate) use stop::a_round_stops;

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
            &OwnSurfaces::new(),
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
    stop::collect_ends(body, faces, &mut carried, cx)?;
    cx.metered(&mut budget, |cx| {
        stop::under_square_ends(body, faces, &mut carried, &asks, cx)
    })?;
    let stop::Layers {
        outer,
        middle,
        inner,
    } = stop::layers(body, &carried, cx)?;
    // The end triangles of nested bevels stay until their own layer.
    // Refuse an explicitly picked triangle before any layer is removed.
    let between = with_ends(body, &middle, faces, cx)?;
    let inside = with_ends(body, &inner, faces, cx)?;
    if let Some(&end) = between.iter().find(|id| inside.contains(id)) {
        return Err(unsupported(end, BlendWhy::Supports));
    }
    let mut gone = swept_ends(body, &outer);
    stop::include(body, &outer, faces, &mut gone)?;
    flat_end::include(body, &outer, faces, &mut gone, cx)?;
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
            |cx| scx_local::delete_picks_alone(b, ids, cx).map_err(OffsetError::Local),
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

// The faces that come off with a layer: its own, the triangles its bevels end on, and its rounds'
// flat ends.
fn with_ends(
    body: &Brep,
    layer: &[Carried],
    picks: &[FaceId],
    cx: &Cx<'_>,
) -> Result<Vec<FaceId>, OffsetError> {
    let mut ids = layer.iter().map(|c| c.face).collect();
    stop::include(body, layer, picks, &mut ids)?;
    flat_end::include(body, layer, picks, &mut ids, cx)?;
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
        scx_local::delete_picks_alone(b, ids, cx).map_err(OffsetError::Local)
    })?;
    let laid = (&[][..], Offsetting::Faces, MixedPatch::Current);
    let mut done = rebuild(
        stock,
        &OwnSurfaces::new(),
        layer,
        off.kind(),
        laid,
        cx,
        step,
    )?;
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
    // The clipping plane can also miss the small parallel without
    // initially having to take a round off its cap.
    pub(crate) fn without(
        body: &Brep,
        cx: &mut Cx<'_>,
        step: impl Fn(&Brep, &mut Cx<'_>) -> Result<Done<scx_local::Moved>, OffsetError>,
    ) -> Result<Done<scx_local::Moved>, OffsetError> {
        let mut budget = cx.budget();
        match cx.metered(&mut budget, |cx| step(body, cx)) {
            Ok(done) => Ok(done),
            Err(error) => {
                let spent = budget.used();
                let mut done =
                    cx.metered(&mut budget, |cx| reclip::retry(body, &[], error, cx, step))?;
                done.report = done.report.plus_work(spent);
                Ok(done)
            }
        }
    }

    pub(crate) fn set_radius(&mut self, face: FaceId, radius: Length) -> Result<(), OffsetError> {
        let c = self
            .carried
            .iter_mut()
            .find(|c| c.face == face && matches!(c.size, AskSize::Radius(_)))
            .ok_or_else(|| unsupported(face, BlendWhy::Chain))?;
        // A changed radius may join a neighbouring equal-size group.
        // Keep the mitre when that happens, including on a later edit.
        c.linked = true;
        c.size = AskSize::Radius(radius);
        Ok(())
    }

    pub(crate) fn apply(
        &self,
        body: &Brep,
        cx: &mut Cx<'_>,
        step: impl Fn(&Brep, &mut Cx<'_>) -> Result<Done<scx_local::Moved>, OffsetError>,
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
        step: impl Fn(&Brep, &mut Cx<'_>) -> Result<Done<scx_local::Moved>, OffsetError>,
    ) -> Result<Done<scx_local::Moved>, OffsetError> {
        move_turn(body, &self.carried, self.sharp, self.corner, cx, step)
    }
}

fn move_turn(
    body: &Brep,
    carried: &[Carried],
    sharp: Done<scx_local::Deleted>,
    corner: Option<mixed::Corner>,
    cx: &mut Cx<'_>,
    step: impl Fn(&Brep, &mut Cx<'_>) -> Result<Done<scx_local::Moved>, OffsetError>,
) -> Result<Done<scx_local::Moved>, OffsetError> {
    let patch = corner.map(|c| c.patch);
    let mut budget = cx.budget();
    let mut out = match cx.metered(&mut budget, |cx| {
        apply_turn(
            body,
            carried,
            sharp.kind(),
            (patch.as_slice(), MixedPatch::Current),
            cx,
            |b, cx| step(b, cx).map(Some),
        )
    }) {
        Ok(done) => done,
        Err(error) if corner.is_none() => {
            let spent = budget.used();
            let mut out = cx.metered(&mut budget, |cx| {
                reclip::retry(body, carried, error, cx, step)
            })?;
            out.report = out.report.plus_work(spent);
            out
        }
        Err(error) => return Err(error),
    };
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
    } = stop::layers(body, carried, cx)?;
    let laid = (bridges, Offsetting::Faces, mixed_patch);
    let mut out = rebuild(
        body,
        &OwnSurfaces::new(),
        &outer,
        sharp,
        laid,
        cx,
        |stock, cx| {
            if inner.is_empty() {
                return step(stock, cx);
            }
            // Recognize stops on the original body, just as restore does.
            // Removing an outer blend can change the shape of a neighbour.
            // perf: each layer is a removal of its own. Where the walls are nets its cut can take
            // minutes in scx-boolean's edge and face contacts: seen on a block with four blends
            // in a chain, an edit that was refused at once while the bevel's size was misread.
            let inside = with_ends(body, &inner, &[], cx)?;
            if middle.is_empty() {
                return strip(stock, &inner, &inside, cx, step).map(Some);
            }
            let between = with_ends(body, &middle, &[], cx)?;
            strip(stock, &middle, &between, cx, |base, cx| {
                strip(base, &inner, &inside, cx, step).map(Some)
            })
            .map(Some)
        },
    )?;
    for c in carried {
        stop::restore(body, c, &mut out, cx)?;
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

/// [`heal`] of a user's pick: the bare ends of a bevel across a round's
/// end arc go with it and are said ([`end_bevel`]), so is the flat a blend
/// stopped in ([`scx_blend::say_ends_gone`]), and so are the triangles at
/// the ends of a chord chamfer that close
/// ([`scx_local::delete_picks_and_ends`]). A chord chamfer's end goes only
/// where it is proved covered, whichever reads it, and is said once: the
/// blend's own flat as that, any other as used up. A step inside another
/// operation asks [`heal`] itself, which says nothing of them.
pub(crate) fn heal_picked(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<scx_local::Deleted>, OffsetError> {
    let mut picks = faces.to_vec();
    let ends = end_bevel::include(body, &mut picks, cx.stop)?;
    let mut gone = Vec::new();
    match heal_with(body, &picks, &mut gone, By::Person, cx) {
        Ok(done) => Ok(scx_blend::say_ends_gone(
            ends.say(done),
            body,
            &picks,
            &gone,
        )),
        Err(OffsetError::Local(error)) => {
            let error = ends.name(body, error);
            Err(OffsetError::Local(scx_blend::name_ends_left(
                body, &picks, &gone, error, cx,
            )))
        }
        Err(error) => Err(error),
    }
}

pub(crate) fn heal(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<scx_local::Deleted>, OffsetError> {
    heal_with(body, faces, &mut Vec::new(), By::Step, cx)
}

/// Whose pick is healed, where it is no upright's: with which of the blends' own ends, and how it is
/// deleted.
#[derive(Clone, Copy)]
enum By {
    /// A person's: an end of a chord chamfer goes only where it is proved covered.
    Person,
    /// A step's inside another operation.
    Step,
}

impl By {
    /// `faces` and those of the blends' own ends that go with them.
    fn ends(self, b: &Brep, faces: &[FaceId], cx: &mut Cx<'_>) -> Result<Vec<FaceId>, LocalError> {
        match self {
            Self::Person => scx_blend::with_flat_ends_covered(b, faces, cx),
            Self::Step => scx_blend::with_flat_ends(b, faces, cx),
        }
    }

    /// The deletion of `faces`.
    fn delete(
        self,
        b: &Brep,
        faces: &[FaceId],
        cx: &mut Cx<'_>,
    ) -> Result<Done<scx_local::Deleted>, LocalError> {
        match self {
            Self::Person => scx_local::delete_picks_and_ends(b, faces, cx),
            Self::Step => scx_local::delete_picks_alone(b, faces, cx),
        }
    }
}

/// [`heal`] `by` whom, `gone` left with the faces deleted where the blends' own ends were read:
/// `faces` and those ends.
fn heal_with(
    body: &Brep,
    faces: &[FaceId],
    gone: &mut Vec<FaceId>,
    by: By,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_local::Deleted>, OffsetError> {
    if let Some(off) = super::Aside::off(body, faces, &[], cx)? {
        return off.back(body, Offsetting::Faces, cx, |b, cx| {
            heal_with(b, faces, gone, by, cx).map(Some)
        });
    }
    let Some((wall, caps)) = upright(body, faces) else {
        *gone = by.ends(body, faces, cx).map_err(OffsetError::Local)?;
        return by.delete(body, gone, cx).map_err(OffsetError::Local);
    };
    let lost = || unsupported(wall, BlendWhy::Supports);
    let mut budget = cx.budget();
    let mut turn = cx
        .metered(&mut budget, |cx| take_off(body, &caps, &[], cx))?
        .ok_or_else(lost)?;
    // The rims must be off already. Where a blend stands on one of them
    // only that blend is, and the heal below would meet the round itself.
    if !stop::layers(body, &turn.carried, cx)?.inner.is_empty() {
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
        |cx| {
            scx_local::delete_picks_alone(&turn.sharp.body, &[*pick], cx)
                .map_err(OffsetError::Local)
        },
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
