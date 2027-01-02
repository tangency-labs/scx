// Written for solidcorex. Apache-2.0.
//! A chamfer can end at the vertex where one support runs onto a
//! cylindrical round. Its triangular termination and the sloping
//! face both touch the same two supports. Take them off together
//! and distinguish their histories when the rails are put back.

use super::super::{Pay, Walls, beside, one_each, stored_on};
use super::{AskSize, BlendWhy, Brep, Carried, Done, FaceId, OffsetError, Surface, unsupported};
use scx_brep::{EdgeId, EdgeShape, Origin, Origins};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use std::borrow::Cow;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

struct End {
    face: FaceId,
    wall: FaceId,
    edges: [EdgeId; 3],
}

fn read(b: &Brep, bevel: FaceId, supports: [FaceId; 2], patch: FaceId) -> Option<End> {
    let triangle = b.face(patch)?;
    let Surface::Plane(end) = triangle.surface() else {
        return None;
    };
    let mut ring = triangle.loops();
    if ring.len() != 1 || ring.next()?.len() != 3 {
        return None;
    }
    let mut sides = [None; 3];
    let mut wall = None;
    let [a, b_side] = supports;
    for u in triangle.uses() {
        let e = u.edge();
        if e.fins().len() != 2
            || !matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        {
            return None;
        }
        let other = e.fins().find(|f| f.face != patch)?.face;
        let slot = if let Some(i) = [a, b_side, bevel].iter().position(|&f| f == other) {
            i
        } else {
            // On a square end the whole side can be the round's
            // tangent rail, instead of only the tip meeting it.
            let Surface::Cylinder(c) = b.face(other)?.surface() else {
                return None;
            };
            if wall.replace(other).is_some() {
                return None;
            }
            let zone = b.resolution().zone().mm();
            supports.iter().position(|&id| {
                let Some(Surface::Plane(pl)) = b.face(id).map(scx_brep::Face::surface) else {
                    return false;
                };
                let n = pl.frame().z().as_vec();
                let dist = |x: scx_num::vector3d::Point3| (x - pl.frame().origin()).dot(n).abs();
                n.dot(c.frame().z().as_vec()).abs() <= scx_local::TANGENT_ANGLE
                    && (dist(c.frame().origin()) - c.radius().mm()).abs() <= zone
                    && dist(e.start().point()) <= zone
                    && dist(e.end().point()) <= zone
            })?
        };
        sides.get_mut(slot)?.replace(e);
    }
    let [Some(left), Some(right), Some(base)] = sides else {
        return None;
    };
    for source in supports {
        let Surface::Plane(p) = b.face(source)?.surface() else {
            return None;
        };
        if p.frame().z().as_vec().dot(end.frame().z().as_vec()).abs() > scx_local::TANGENT_ANGLE {
            return None;
        }
    }
    // A regular three-plane corner has no fourth face at its tip.
    let tip = [left.start(), left.end()]
        .into_iter()
        .find(|v| right.ends().contains(&v.id()))?;
    let degree = if wall.is_some() { 3 } else { 4 };
    let mut count = 0;
    for e in tip.edges() {
        count += 1;
        if count > 4 || e.fins().len() != 2 {
            return None;
        }
        if e.id() == left.id() || e.id() == right.id() {
            continue;
        }
        let other = e.fins().find(|f| !supports.contains(&f.face))?.face;
        if !matches!(b.face(other)?.surface(), Surface::Cylinder(_))
            || wall.replace(other).is_some_and(|prev| prev != other)
        {
            return None;
        }
    }
    if count != degree {
        return None;
    }
    Some(End {
        face: patch,
        wall: wall?,
        edges: [left.id(), right.id(), base.id()],
    })
}

fn ends(b: &Brep, id: FaceId, supports: [FaceId; 2]) -> Vec<End> {
    let Some(f) = b.face(id) else {
        return Vec::new();
    };
    if f.loops().len() != 1 || f.uses().take(5).count() != 4 {
        return Vec::new();
    }
    f.uses()
        .filter_map(|u| {
            let e = u.edge();
            if e.fins().len() != 2 {
                return None;
            }
            let peer = e.fins().find(|f| f.face != id)?.face;
            if supports.contains(&peer) {
                return None;
            }
            read(b, id, supports, peer)
        })
        .collect()
}

pub(super) fn include(
    b: &Brep,
    carried: &[Carried],
    picked: &[FaceId],
    gone: &mut Vec<FaceId>,
) -> Result<(), OffsetError> {
    for c in carried {
        if matches!(c.size, AskSize::Chamfer(_)) {
            for end in ends(b, c.face, c.supports) {
                if picked.contains(&end.face) || gone.contains(&end.face) {
                    return Err(unsupported(c.face, BlendWhy::Supports));
                }
                gone.push(end.face);
            }
        }
    }
    Ok(())
}

/// Names the triangle a named chamfer stops in for the one it was. A square end has its name from
/// [`super::flat_end::name_square`].
pub(super) fn restore<K>(
    b: &Brep,
    c: &Carried,
    out: &mut Done<K>,
    budget: &mut Budget,
    cx: &mut super::Cx<'_>,
) -> Result<(), OffsetError> {
    if !matches!(c.size, AskSize::Chamfer(_)) {
        return Ok(());
    }
    let square = super::flat_end::square(b, c, budget, cx)?;
    let mut old = ends(b, c.face, c.supports);
    old.retain(|e| !square.iter().any(|s| s.face == e.face));
    if old.is_empty() {
        return Ok(());
    }
    let bad = || unsupported(c.face, BlendWhy::Supports);
    let [a, z] = c.supports.map(|id| out.changes.faces.kept(id));
    let ([a], [z]) = (a.as_slice(), z.as_slice()) else {
        return Err(bad());
    };
    let mut now = out
        .changes
        .faces
        .kept(c.face)
        .into_iter()
        .flat_map(|id| ends(&out.body, id, [*a, *z]))
        .collect::<Vec<_>>();
    if !square.is_empty() {
        let made = out.changes.faces.kept(c.face);
        let ends = scx_blend::square_ends_of(&out.body, &made, &mut cx.budget(), cx.stop)
            .map_err(super::flat_end::spent)?;
        now.retain(|e| !ends.iter().any(|s| s.face == e.face));
    }
    for from in old {
        let walls = out.changes.faces.kept(from.wall);
        let mut matched = now
            .iter()
            .enumerate()
            .filter(|(_, e)| walls.contains(&e.wall));
        let (at, _) = matched.next().ok_or_else(bad)?;
        if matched.next().is_some() {
            return Err(bad());
        }
        let to = now.swap_remove(at);
        let (_, origin) = out
            .changes
            .faces
            .created
            .iter_mut()
            .find(|(id, _)| *id == to.face)
            .ok_or_else(bad)?;
        *origin = Origins::new(vec![Origin::Face(from.face)]);
        // An enclosing rebuild may already have composed the end
        // into a split of the bevel. It has its own origin now.
        out.changes.faces.split.retain_mut(|split| {
            if split.from != from.face {
                split.pieces.retain(|&face| face != to.face);
            }
            split.pieces.len() >= 2
        });
        for (edge, source) in to.edges.into_iter().zip(from.edges) {
            let (_, origin) = out
                .changes
                .edges
                .created
                .iter_mut()
                .find(|(id, _)| *id == edge)
                .ok_or_else(bad)?;
            *origin = Origins::new(vec![Origin::Edge(source)]);
        }
    }
    if !now.is_empty() {
        return Err(bad());
    }
    Ok(())
}

/// A torus that stands on an end of the round `round`, a second round there and no rim's, and is
/// not itself in `carried`. The round can have one at each of its ends: every one is asked.
fn unread_second(body: &Brep, round: FaceId, carried: &[Carried]) -> Option<FaceId> {
    let wall = body.face(round)?;
    if !matches!(wall.surface(), Surface::Cylinder(_)) {
        return None;
    }
    let peers = |id| {
        body.face(id)
            .into_iter()
            .flat_map(|f| f.uses().flat_map(|u| u.edge().fins().map(|n| n.face)))
            .filter(move |&f| f != id)
    };
    peers(round).find(|&g| {
        if carried.iter().any(|c| c.face == g) {
            return false;
        }
        let round_walls: Vec<_> = peers(g)
            .filter(|&f| {
                matches!(
                    body.face(f).map(scx_brep::Face::surface),
                    Some(Surface::Cylinder(_))
                )
            })
            .collect();
        crate::blends::stands_on(body, g, &round_walls)
    })
}

/// The rounds of `carried` that `c` ends on: any round at the tip of a square end, where the edge goes
/// on along the round, and for a named chamfer a cylinder at a triangular stop or at an arc. That edge
/// is there only with the round, so a blend put back before it would run past (row PF9234).
fn end_rounds<'a>(
    body: &Brep,
    c: &Carried,
    carried: &'a [Carried],
    budget: &mut Budget,
    cx: &mut super::Cx<'_>,
) -> Result<Vec<&'a Carried>, OffsetError> {
    let mut tips: BTreeSet<FaceId> = BTreeSet::new();
    for end in super::flat_end::square(body, c, budget, cx)? {
        let at = body.vertex(end.tip);
        let edges = at.into_iter().flat_map(scx_brep::Vertex::edges);
        tips.extend(edges.flat_map(|e| e.fins().map(|n| n.face).collect::<Vec<_>>()));
    }
    if !matches!(c.size, AskSize::Chamfer(_)) {
        let round = |r: &&Carried| matches!(r.size, AskSize::Radius(_)) && tips.contains(&r.face);
        return Ok(carried
            .iter()
            .filter(|r| r.face != c.face)
            .filter(round)
            .collect());
    }
    let mut walls: Vec<_> = ends(body, c.face, c.supports)
        .iter()
        .map(|end| end.wall)
        .collect();
    for u in body.face(c.face).into_iter().flat_map(scx_brep::Face::uses) {
        let edge = u.edge();
        if let EdgeShape::Curve {
            curve: Curve::Circle(_) | Curve::Ellipse(_),
            ..
        } = edge.shape()
        {
            walls.extend(edge.fins().map(|n| n.face));
        }
    }
    let cylinder = |f: FaceId| {
        let on = body.face(f).map(scx_brep::Face::surface);
        matches!(on, Some(Surface::Cylinder(_)))
    };
    Ok(carried
        .iter()
        .filter(|r| r.face != c.face)
        .filter(|r| {
            let round = matches!(r.size, AskSize::Radius(_));
            (round && tips.contains(&r.face)) || (walls.contains(&r.face) && cylinder(r.face))
        })
        .collect())
}

/// The corners of `face` where two edges run off it, neither along it. Where a named chamfer's
/// rail meets the rail of a round it ends on, as with setback and radius equal on a square
/// section, is one. The count is a signal for the plan and proves nothing: neither that the
/// sizes are equal nor that `face` can't be deleted alone, which [`scx_local::delete_faces`]
/// decides by its runs and ridges. It is there for a chamfer with such a round at each end:
/// two corners are more than a closure on four runs keeps, and the chamfer comes off with them.
fn kept_corners(body: &Brep, face: FaceId) -> usize {
    let mut corners = BTreeSet::new();
    for u in body.face(face).into_iter().flat_map(scx_brep::Face::uses) {
        let e = u.edge();
        for v in [e.start(), e.end()] {
            let off = v
                .edges()
                .filter(|e| !e.fins().any(|n| n.face == face))
                .count();
            if off == 2 {
                corners.insert(v.id());
            }
        }
    }
    corners.len()
}

/// The faces beside each face asked for: across its ends, and along its sides. A face is gone
/// round once, however many rounds are held against it.
struct Beside<'a> {
    body: &'a Brep,
    read: BTreeMap<FaceId, [BTreeSet<FaceId>; 2]>,
}

impl Beside<'_> {
    fn of(&mut self, id: FaceId, along: bool) -> &BTreeSet<FaceId> {
        let body = self.body;
        let [ends, sides] = self.read.entry(id).or_insert_with(|| {
            let [mut ends, mut sides] = [BTreeSet::new(), BTreeSet::new()];
            if let Some(f) = body.face(id) {
                for e in f.uses().map(scx_brep::Use::edge) {
                    let set = if crate::blends::rules(f.surface(), e.shape()) {
                        &mut sides
                    } else {
                        &mut ends
                    };
                    set.extend(e.fins().map(|n| n.face).filter(|&n| n != id));
                }
            }
            [ends, sides]
        });
        if along { sides } else { ends }
    }
}

/// Whether one of the cylindrical `rounds` stops at another, square in a flat of its own or against
/// it ([`stops`]), so that they come off a layer at a time. Each is read between the two flats its
/// sides run along; one that has other sides is passed over.
pub(crate) fn a_round_stops(
    body: &Brep,
    rounds: &BTreeSet<FaceId>,
    cx: &super::Cx<'_>,
) -> Result<bool, OffsetError> {
    let mut beside = Beside {
        body,
        read: BTreeMap::new(),
    };
    let supports = |&id: &FaceId| {
        let sides: Vec<_> = beside.of(id, true).iter().copied().collect();
        Some((id, <[FaceId; 2]>::try_from(sides).ok()?))
    };
    let read: Vec<_> = rounds.iter().filter_map(supports).collect();
    if !stops(body, &read).is_empty() {
        return Ok(true);
    }
    for (id, on) in read {
        let ends = scx_blend::square_ends(body, id, on, &mut cx.budget(), cx.stop)
            .map_err(super::flat_end::spent)?;
        let at = |e| !super::flat_end::rounds_at(body, e).is_disjoint(rounds);
        if ends.iter().any(at) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The pairs `(c, r)` of `rounds`, each given with its supports, where the round `c` was cut off by the wider round `r` at a
/// corner whose third edge is rounded too, with no round of the corner itself: two rim rounds
/// that stop at an upright one. Put back together, `c` and `r` would share a corner round the
/// body did not have, so `c` is put back after `r` (row PF9431). Two rounds beside a sharp third
/// edge are mitred, and go together. Read of the body alone: the sizes asked for may already be
/// others.
fn stops(body: &Brep, rounds: &[(FaceId, [FaceId; 2])]) -> BTreeSet<(FaceId, FaceId)> {
    let cylinder = |id| match body.face(id).map(scx_brep::Face::surface) {
        Some(Surface::Cylinder(k)) => Some(k.radius()),
        _ => None,
    };
    let rounds: Vec<_> = rounds
        .iter()
        .filter_map(|&(id, on)| Some((id, on, cylinder(id)?)))
        .collect();
    let mut beside = Beside {
        body,
        read: BTreeMap::new(),
    };
    let mut found = BTreeSet::new();
    for &(c, below, own) in &rounds {
        for &(r, beyond, other) in &rounds {
            if own >= other {
                continue;
            }
            let Some(&shared) = below.iter().find(|s| beyond.contains(s)) else {
                continue;
            };
            if !beside.of(r, false).contains(&c) || !beside.of(c, false).contains(&r) {
                continue;
            }
            let thirds: Vec<_> = beside
                .of(r, false)
                .iter()
                .copied()
                .filter(|&t| t != c && cylinder(t).is_some())
                .collect();
            if thirds.into_iter().any(|t| {
                let sides = beside.of(t, true);
                let mut walls = below.iter().chain(&beyond);
                walls.all(|s| *s == shared || sides.contains(s))
            }) {
                found.insert((c, r));
            }
        }
    }
    found
}

/// The blends taken off first and put back last, those they stand on, and those that
/// these stand on.
pub(super) struct Layers<'a> {
    pub(super) outer: Cow<'a, [Carried]>,
    pub(super) middle: Vec<Carried>,
    pub(super) inner: Cow<'a, [Carried]>,
}

// When the adjacent round must follow too, its rail defines the
// stopping vertex. Restore that round before laying out the bevel.
pub(super) fn layers<'a>(
    body: &Brep,
    carried: &'a [Carried],
    budget: &mut Budget,
    cx: &mut super::Cx<'_>,
) -> Result<Layers<'a>, OffsetError> {
    // A second round that is not carried here was not read as one, since a
    // third blend took its place on a wall. Its round can't come off alone.
    for round in carried {
        if let Some(second) = unread_second(body, round.face, carried) {
            return Err(unsupported(second, BlendWhy::Chain));
        }
    }
    // A stored blend can sit on a round that follows the same edit. Taking
    // both off in one pass loses the edge between the round and the other
    // support. Peel the dependent faces first, then reblend in reverse.
    // A named chamfer can also stop on the round. Its other two
    // supports are planar, but it needs the end of the cylinder
    // before its trim or its triangular termination can be rebuilt.
    // A rim round stands on the upright round it stops at, against it ([`stops`]) or square.
    let rounds: Vec<_> = carried.iter().map(|c| (c.face, c.supports)).collect();
    let stops = stops(body, &rounds);
    // The rounds each blend ends on.
    let mut ending: BTreeMap<FaceId, Vec<&Carried>> = BTreeMap::new();
    if carried.len() > 1 {
        for c in carried {
            let on = end_rounds(body, c, carried, budget, cx)?;
            if !on.is_empty() {
                ending.insert(c.face, on);
            }
        }
    }
    if carried.len() > 1
        && carried.iter().any(|c| {
            stops.iter().any(|&(rim, _)| rim == c.face)
                || ending.contains_key(&c.face)
                || matches!(c.size, AskSize::Chamfer(_))
                || matches!(
                    body.face(c.face).map(scx_brep::Face::surface),
                    Some(Surface::Procedural(_) | Surface::Cone(_) | Surface::Torus(_))
                )
        })
    {
        let ids: BTreeSet<_> = carried.iter().map(|c| c.face).collect();
        let supported = |c: &Carried, on: &BTreeSet<FaceId>| {
            c.supports.iter().any(|&f| f != c.face && on.contains(&f))
        };
        // Whether `c` stands on a face of `on`: on a support, or on a carried round it ends on. A chamfer planned to come off with its rounds
        // ([`kept_corners`]) is of their layer: it stands on what they stand on.
        let depends = |c: &Carried, on: &BTreeSet<FaceId>| {
            if supported(c, on)
                || stops
                    .iter()
                    .any(|(rim, round)| *rim == c.face && on.contains(round))
            {
                return true;
            }
            let Some(rounds) = ending.get(&c.face) else {
                return false;
            };
            if matches!(c.size, AskSize::Chamfer(_)) && kept_corners(body, c.face) > 1 {
                rounds.iter().any(|r| supported(r, on))
            } else {
                rounds.iter().any(|r| on.contains(&r.face))
            }
        };
        // A chamfer can stop on a round whose own support is a carried bevel.
        // The same rule at every depth.
        let above = |on: &BTreeSet<FaceId>| -> BTreeSet<FaceId> {
            carried
                .iter()
                .filter(|c| depends(c, on))
                .map(|c| c.face)
                .collect()
        };
        let top = above(&ids);
        let tips = above(&top);
        // Three layers at most. A blend on a fourth, or in a cycle, loses what it
        // stands on whichever pass takes it off, so it can never be put back: it is
        // named here.
        if let Some(c) = carried.iter().find(|c| depends(c, &tips)) {
            return Err(unsupported(c.face, BlendWhy::Chain));
        }
        if !top.is_empty() {
            let (nested, inner): (Vec<_>, Vec<_>) =
                carried.iter().cloned().partition(|c| top.contains(&c.face));
            let (outer, middle) = if tips.is_empty() {
                (nested, Vec::new())
            } else {
                nested.into_iter().partition(|c| tips.contains(&c.face))
            };
            return Ok(Layers {
                outer: Cow::Owned(outer),
                middle,
                inner: Cow::Owned(inner),
            });
        }
    }
    Ok(Layers {
        outer: Cow::Borrowed(carried),
        middle: Vec::new(),
        inner: Cow::Borrowed(&[]),
    })
}

/// The rounds under the blends of `carried` that stop square at one, read on the body without those
/// blends and what stands on them. The flat of such an end parts the round's rail (row `PF9234`), so on
/// the body itself the round is not read, nor two that meet there. The blends and what stands on them
/// keep what was read of them.
///
/// perf: up to two removals, made again when the layers come off.
pub(super) fn under_square_ends(
    body: &Brep,
    picks: &[FaceId],
    carried: &mut Vec<Carried>,
    asks: &[(FaceId, super::Length)],
    cx: &mut super::Cx<'_>,
) -> Result<(), OffsetError> {
    let on = |c: &Carried, f: FaceId| c.supports.contains(&f) && c.supports[0] != c.supports[1];
    // Two that part one round come off together: the flat of either hides it.
    let mut stopped: Vec<Carried> = Vec::new();
    let mut budget = cx.budget();
    for c in carried.iter() {
        let round = match c.size {
            AskSize::Chamfer(_) => false,
            AskSize::Radius(_) => c.section == super::Section::Circle,
            _ => continue,
        };
        if c.linked && !round {
            continue;
        }
        let ends = super::flat_end::square(body, c, &mut budget, cx)?;
        let at_round = |end| !super::flat_end::rounds_at(body, end).is_empty();
        // a chamfer that comes off with its rounds has none to be read without it
        if ends.iter().any(at_round) && (round || kept_corners(body, c.face) <= 1) {
            stopped.push(c.clone());
        }
    }
    if stopped.is_empty() {
        return Ok(());
    }
    // the rounds of a chain come off whole
    if stopped.iter().any(|c| c.linked) {
        let rest = carried.iter().filter(|c| c.linked);
        let rest = rest.filter(|c| !stopped.iter().any(|s| s.face == c.face));
        let rest: Vec<_> = rest.cloned().collect();
        stopped.extend(rest);
    }
    let is_stopped = |f: FaceId| stopped.iter().any(|s| s.face == f);
    let over: Vec<Carried> = (carried.iter())
        .filter(|c| !is_stopped(c.face) && stopped.iter().any(|s| on(c, s.face)))
        .cloned()
        .collect();
    // a blend on one of those is a layer too many, which [`layers`] names
    if (carried.iter()).any(|c| over.iter().any(|o| on(c, o.face))) {
        return Ok(());
    }
    let mut without = |b: &Brep, layer: &[Carried]| {
        let gone = super::with_ends(body, layer, picks, &mut budget, cx)?;
        // (only read, and the edit that follows has its own gate)
        scx_local::delete_faces_before_gate(b, &gone, cx)
            .map(|done| done.body)
            .map_err(OffsetError::Local)
    };
    let bare = if over.is_empty() {
        without(body, &stopped)?
    } else {
        let first = without(body, &over)?;
        without(&first, &stopped)?
    };
    let below = super::found(
        &bare,
        &crate::read_nets::OwnSurfaces::new(),
        asks,
        super::Moves::Turned,
        (super::Picks::Not, &BTreeSet::new()),
        cx,
    )?;
    for round in below {
        match carried.iter_mut().find(|c| c.face == round.face) {
            Some(c) => *c = round,
            None => carried.push(round),
        }
    }
    Ok(())
}

// The square stop can split the tangent rail between the support
// and the end triangle. Read that round on the reunited rail.
pub(super) fn uncover(
    b: &Brep,
    sharp: &Brep,
    carried: &mut Vec<Carried>,
    asks: &[(FaceId, super::Length)],
    cx: &mut super::Cx<'_>,
) -> Result<(), OffsetError> {
    let [bevel] = carried.as_slice() else {
        return Ok(());
    };
    if !matches!(bevel.size, AskSize::Chamfer(_)) {
        return Ok(());
    }
    let stops = ends(b, bevel.face, bevel.supports);
    if stops.is_empty() {
        return Ok(());
    }
    let mut adjacent = super::found(
        sharp,
        &crate::read_nets::OwnSurfaces::new(),
        asks,
        super::Moves::Turned,
        (super::Picks::Not, &BTreeSet::new()),
        cx,
    )?;
    if let Some(round) = adjacent.pop() {
        if !adjacent.is_empty()
            || !matches!(round.size, AskSize::Radius(_))
            || !stops.iter().any(|e| e.wall == round.face)
        {
            return Err(unsupported(bevel.face, BlendWhy::Supports));
        }
        carried.insert(0, round);
    }
    Ok(())
}

/// `n` units of a look at once, the stop asked first.
fn paying<'a>(
    budget: &'a mut Budget,
    stop: &'a Stop,
) -> impl FnMut(usize) -> Result<(), OffsetError> + 'a {
    move |n| {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(n as u64).map_err(|_| OffsetError::Exhausted)
    }
}

/// `ids` as a set, made in `at` when it is first asked for: a unit for each before it is put in, and
/// nothing where nobody asks.
fn once<'s>(
    at: &'s mut Option<BTreeSet<FaceId>>,
    ids: impl IntoIterator<Item = FaceId>,
    pay: &mut Pay<'_>,
) -> Result<&'s mut BTreeSet<FaceId>, OffsetError> {
    if at.is_none() {
        let mut set = BTreeSet::new();
        for id in ids {
            pay(1)?;
            set.insert(id);
        }
        *at = Some(set);
    }
    Ok(at.get_or_insert_default())
}

/// A second blend at a normal end has no stored definition: a bevel is a
/// cone there, a round a torus. Only consider the circular ends of the cylindrical rounds already being carried.
///
/// Every use and fin of the rounds, and each stored blend read beside them, is paid for, found or not.
/// The `picks` and the faces carried already are read, and paid for, when there is an end to ask them of.
pub(super) fn collect_ends(
    b: &Brep,
    picks: &[FaceId],
    carried: &mut Vec<Carried>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<(), OffsetError> {
    let mut ends = Vec::new();
    let (mut known, mut picked) = (None, None);
    let mut read = BTreeMap::new();
    for round in carried.iter() {
        super::step(budget, stop)?;
        let Some(wall) = b.face(round.face) else {
            continue;
        };
        if !matches!(wall.surface(), Surface::Cylinder(_))
            || round.section != super::Section::Circle
        {
            continue;
        }
        let asked = (picks, &mut picked);
        for bevel in tilted_bevels(b, round, asked, &mut read, (budget, stop))? {
            let faces = carried.iter().map(|c| c.face);
            if once(&mut known, faces, &mut paying(budget, stop))?.insert(bevel.face) {
                ends.push(bevel);
            }
        }
        for u in wall.uses() {
            super::step(budget, stop)?;
            let edge = u.edge();
            for _ in edge.fins() {
                super::step(budget, stop)?;
            }
            if !matches!(
                edge.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) {
                continue;
            }
            if let Some(other) = edge.fins().find(|f| f.face != round.face)
                && let Some(end) = end_blend(b, round, other.face, (budget, stop))?
            {
                let pay = &mut paying(budget, stop);
                let faces = carried.iter().map(|c| c.face);
                if !once(&mut picked, picks.iter().copied(), pay)?.contains(&end.face)
                    && once(&mut known, faces, pay)?.insert(end.face)
                {
                    ends.push(end);
                }
            }
        }
    }
    carried.extend(ends);
    Ok(())
}

/// The bevels stored by their definition between the cylinder round `round` and a flat cap, as on a cap
/// that leans to it. When a wall of the round moves the round follows, and such a bevel loses its rail
/// on it, though the wall is none of its supports. Its square ends, and the piece it may have beyond
/// the round, are read with it.
///
/// A stored blend beside the round that is no such bevel is no part of this, whatever its size: only
/// what lies on its supports is read, once for all the rounds it stands beside (`read`).
///
/// # Errors
///
/// [`BlendWhy::Supports`] for such a bevel among the `picks`, and [`BlendWhy::Size`] for one of two
/// setbacks.
fn tilted_bevels(
    b: &Brep,
    round: &Carried,
    (picks, picked): (&[FaceId], &mut Option<BTreeSet<FaceId>>),
    read: &mut BTreeMap<FaceId, Option<(Walls, bool)>>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Vec<Carried>, OffsetError> {
    let mut pay = paying(budget, stop);
    let mut ids: BTreeSet<FaceId> = BTreeSet::new();
    for u in (b.face(round.face).into_iter()).flat_map(scx_brep::Face::uses) {
        let e = u.edge();
        pay(1 + e.fins().len())?;
        ids.extend(e.fins().map(|n| n.face));
    }
    let flat = |f: &FaceId| {
        b.face(*f)
            .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
    };
    let own = crate::read_nets::OwnSurfaces::new();
    let mut out = Vec::new();
    for id in ids {
        pay(1)?;
        let Some(Surface::Procedural(p)) = b.face(id).map(scx_brep::Face::surface) else {
            continue;
        };
        let super::super::Definition::Blend(s) = p.definition() else {
            continue;
        };
        if s.base().blend().section() != super::Section::Chord {
            continue;
        }
        // with whether a flat is among them, told once for all the rounds it stands beside
        let known = match read.entry(id) {
            Entry::Occupied(known) => known.into_mut(),
            Entry::Vacant(new) => {
                let walls = beside(b, &own, (id, s), &mut pay)?;
                new.insert(walls.map(|walls| {
                    let capped = walls.iter().any(|w| w.keys().any(flat));
                    (walls, capped)
                }))
            }
        };
        // before the sizes: the bevel of two other faces is not this rule's to refuse
        let Some((walls, _)) = known
            .as_ref()
            .filter(|(walls, capped)| *capped && walls.iter().any(|w| w.contains_key(&round.face)))
        else {
            continue;
        };
        let Some(on) = one_each(id, walls)? else {
            continue;
        };
        if once(picked, picks.iter().copied(), &mut pay)?.contains(&id) {
            return Err(unsupported(id, BlendWhy::Supports));
        }
        let Some((supports, size, section)) = stored_on(id, s, on.map(|(g, _)| g))? else {
            continue;
        };
        out.push(Carried {
            face: id,
            supports,
            size,
            section,
            route: super::super::Route::Reblend,
            linked: false,
            picked: false,
            stretches: None,
        });
    }
    Ok(out)
}

/// At a normal cut across a round, an equal setback bevel reduces
/// to a cone. Its arcs are on the round and the end plane. Its two
/// hyperbolas must run on the same two walls as the round. A second
/// round reduces to a torus between the same two arcs. Where the end plane goes on past a wall, as in a
/// notch, the blend stops square there and has its own flat in place of that wall (row `PF9234`).
fn end_blend(
    b: &Brep,
    round: &Carried,
    id: FaceId,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<Carried>, OffsetError> {
    // what `second_blend` takes alone: a cap is no such blend, and its ends would be sought all round it
    let four = |f: scx_brep::Face<'_>| {
        matches!(f.surface(), Surface::Cone(_) | Surface::Torus(_))
            && f.loops().len() == 1
            && f.uses().take(5).count() == 4
    };
    if !b.face(id).is_some_and(four) {
        return Ok(None);
    }
    let ends = scx_blend::square_ends_of(b, &[id], budget, stop).map_err(super::flat_end::spent)?;
    let square: Vec<FaceId> = ends
        .iter()
        .filter(|e| e.supports.contains(&round.face))
        .map(|e| e.face)
        .collect();
    Ok(second_blend(b, round, id, &square))
}

/// [`end_blend`], `square` the flats the blend stops in.
fn second_blend(b: &Brep, round: &Carried, id: FaceId, square: &[FaceId]) -> Option<Carried> {
    let patch = b.face(id)?;
    let Surface::Cylinder(cyl) = b.face(round.face)?.surface() else {
        return None;
    };
    let zone = b.resolution().zone().mm();
    let axis = cyl.frame().z().as_vec();
    let on_axis =
        |p: scx_num::vector3d::Point3| (p - cyl.frame().origin()).cross(axis).length() <= zone;
    let (frame, section) = match patch.surface() {
        Surface::Cone(c) if (c.slope().abs() - 1.).abs() <= scx_local::TANGENT_ANGLE => {
            (c.frame(), super::Section::Chord)
        }
        Surface::Torus(t) => (t.frame(), super::Section::Circle),
        _ => return None,
    };
    if patch.loops().len() != 1
        || patch.uses().take(5).count() != 4
        || !on_axis(frame.origin())
        || axis.cross(frame.z().as_vec()).length() > scx_local::TANGENT_ANGLE
    {
        return None;
    }
    let mut near = None;
    let mut far = None;
    let mut sides = [false; 2];
    let mut stopped = 0;
    for u in patch.uses() {
        let edge = u.edge();
        if edge.fins().len() != 2 {
            return None;
        }
        let other = edge.fins().find(|f| f.face != id)?.face;
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return None;
        };
        if let Some(i) = round.supports.iter().position(|&f| f == other) {
            if (section == super::Section::Chord && !matches!(curve, Curve::Hyperbola(_)))
                || !matches!(b.face(other)?.surface(), Surface::Plane(_))
            {
                return None;
            }
            *sides.get_mut(i)? = true;
            continue;
        }
        if square.contains(&other) {
            stopped += 1;
            continue;
        }
        let Curve::Circle(c) = curve else {
            return None;
        };
        if !on_axis(c.frame().origin())
            || axis.cross(c.frame().z().as_vec()).length() > scx_local::TANGENT_ANGLE
        {
            return None;
        }
        if other == round.face {
            if (c.radius().mm() - cyl.radius().mm()).abs() > zone {
                return None;
            }
            near = Some(c.frame().origin());
        } else {
            let Surface::Plane(pl) = b.face(other)?.surface() else {
                return None;
            };
            if axis.cross(pl.frame().z().as_vec()).length() > scx_local::TANGENT_ANGLE {
                return None;
            }
            far = Some((other, c.frame().origin(), c.radius().mm()));
        }
    }
    let (cap, at, radius) = far?;
    let d = (at - near?).dot(axis).abs();
    let walls = sides.iter().filter(|&&s| s).count();
    if walls + stopped != 2 || d <= zone || (radius - cyl.radius().mm() - d).abs() > zone {
        return None;
    }
    // The ball between the arcs touches the round at one and the end plane
    // at the other, so its tube is `d` and its ring the outer arc.
    if let Surface::Torus(t) = patch.surface()
        && ((t.minor().mm() - d).abs() > zone || (t.major().mm() - radius).abs() > zone)
    {
        return None;
    }
    // A bevel looks out between the two faces it joins. The same face
    // the other way round is a flare or an undercut drawn on the body: it
    // stays as drawn, and no blend may be put in its place.
    let out = |f| scx_local::outward_normal(b, f);
    let from_axis = |(p, n): (scx_num::vector3d::Vec3, scx_num::vector3d::Vec3)| {
        let arm = p - cyl.frame().origin().to_vec();
        n.dot(arm - axis * arm.dot(axis))
    };
    let (skin, wall) = (out(id)?, out(round.face)?);
    if from_axis(skin) * from_axis(wall) <= 0. || skin.1.dot(out(cap)?.1) <= 0. {
        return None;
    }
    // At a right angle the setback is the ball radius. Preserve it
    // just like a stored chord when a tilt changes the wedge.
    Some(Carried {
        face: id,
        supports: [round.face, cap],
        size: AskSize::Radius(super::Length::from_mm(d)),
        section,
        route: super::super::Route::Reblend,
        linked: false,
        picked: false,
        stretches: None,
    })
}

#[cfg(test)]
mod tests {
    use super::super::super::{Definition, paid, poles, ran_over};
    use super::*;
    use crate::direct::move_faces;
    use scx_blend::{BlendAsk, Chamfer, EdgeLaw};
    use scx_brep::Document;
    use scx_brep::UseGeom;
    use scx_brep::op::{Cx, PlainCx};
    use scx_curve::Curve2;
    use scx_local::Motion;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::BlendSurface;
    use scx_surface::blend::{LawRound, Measure, Section};

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// The edge of `b` in the corner where x and y are largest, the arc there above `z` once it is
    /// round, or the one below.
    fn corner(b: &Brep, arc: Option<bool>) -> EdgeId {
        let found = b.edges().find(|e| {
            e.ends().iter().all(|&v| {
                let p = b.vertex(v).unwrap().point();
                p.x > 9. && p.y > 9. && arc.is_none_or(|high| (p.z > 5.) == high)
            })
        });
        found.unwrap().id()
    }

    fn blended(b: &Brep, edge: EdgeId, size: AskSize, section: Section, cx: &mut Cx<'_>) -> Brep {
        let ask = BlendAsk {
            edges: vec![edge],
            size,
            section,
        };
        scx_blend::blend(b, &[ask], cx).unwrap().done.body
    }

    /// A block with a leaning lid and one upright edge rounded, that round, and the faces it stands on.
    fn stock(cx: &mut Cx<'_>) -> (Brep, Carried) {
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let b = scx_make::block(&at, [mm(10.); 3], cx).unwrap().body;
        let lid = b
            .faces()
            .find(|f| f.uses().all(|u| u.edge().start().point().z > 5.))
            .unwrap()
            .id();
        let by = Motion::Rotate {
            point: Point3::new(0., 0., 10.),
            axis: Vec3::Y.normalized().unwrap(),
            angle: 0.025,
        };
        let b = move_faces(&b, &[lid], by, cx).unwrap().body;
        let edge = corner(&b, None);
        let walls: Vec<FaceId> = b.edge(edge).unwrap().fins().map(|n| n.face).collect();
        let size = AskSize::Radius(mm(0.4));
        let rounded = blended(&b, edge, size.clone(), Section::Circle, cx);
        let face = rounded.faces().find(|f| b.face(f.id()).is_none()).unwrap();
        let round = Carried {
            face: face.id(),
            supports: walls.try_into().unwrap(),
            size,
            section: Section::Circle,
            route: super::super::super::Route::Reblend,
            linked: false,
            picked: false,
            stretches: None,
        };
        (rounded, round)
    }

    fn collected(
        b: &Brep,
        picks: &[FaceId],
        rounds: &[Carried],
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Vec<FaceId>, OffsetError> {
        let mut all = rounds.to_vec();
        collect_ends(b, picks, &mut all, (budget, stop))?;
        Ok(all.iter().skip(rounds.len()).map(|c| c.face).collect())
    }

    fn chamfered(b: &Brep, size: Chamfer, cx: &mut Cx<'_>) -> (Brep, FaceId) {
        let out = blended(
            b,
            corner(b, Some(true)),
            AskSize::Chamfer(size),
            Section::Chord,
            cx,
        );
        let new = out
            .faces()
            .find(|f| b.face(f.id()).is_none() && matches!(f.surface(), Surface::Procedural(_)));
        let id = new.unwrap().id();
        (out, id)
    }

    /// The bevel on the leaning end goes along, and a round of a varying radius on the other end, whose
    /// size cannot be asked again, does not stand in its way. Picked itself, the bevel is refused.
    #[test]
    fn a_blend_that_is_no_bevel_does_not_stop_the_bevel() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let (b, round) = stock(cx);
        let foot = corner(&b, Some(false));
        let from = b.edge(foot).unwrap().start().id();
        let radii = [mm(0.05), mm(0.15)];
        let law = EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &radii, from).unwrap();
        let b = blended(&b, foot, AskSize::Law(law.into()), Section::Circle, cx);
        // it is beside the round, and its size is one no ask takes back
        let own = crate::read_nets::OwnSurfaces::new();
        let beside_it = b.face(round.face).unwrap().uses().any(|u| {
            u.edge()
                .fins()
                .any(|n| match b.face(n.face).unwrap().surface() {
                    Surface::Procedural(p) => match p.definition() {
                        Definition::Blend(s) => {
                            super::super::super::stored(&b, &own, n.face, s).is_err()
                        }
                        _ => false,
                    },
                    _ => false,
                })
        });
        assert!(beside_it);
        let (b, bevel) = chamfered(&b, Chamfer::Equal(mm(0.2)), cx);
        let rounds = [round];
        let go = Stop::new();
        let mut all = Budget::new(u64::MAX);
        let found = collected(&b, &[], &rounds, (&mut all, &go)).unwrap();
        assert_eq!(found, [bevel]);
        let picked = collected(&b, &[bevel], &rounds, (&mut Budget::new(u64::MAX), &go));
        assert!(
            matches!(&picked, Err(OffsetError::Unsupported(_))),
            "{picked:?}"
        );
        assert!(format!("{picked:?}").contains("Supports"), "{picked:?}");

        // every step is paid: at one unit less it runs out, wherever that is
        let cost = all.used();
        for grant in 0..cost {
            let short = collected(&b, &[], &rounds, (&mut Budget::new(grant), &go));
            assert!(matches!(short, Err(OffsetError::Exhausted)), "{grant}");
        }
        let halt = Stop::new();
        halt.set();
        let halted = collected(&b, &[], &rounds, (&mut Budget::new(cost), &halt));
        assert!(matches!(halted, Err(OffsetError::Stopped)));
        // two rounds beside one blend read what it stands on once
        let two = [&rounds[..], &rounds[..]].concat();
        let mut both = Budget::new(u64::MAX);
        collected(&b, &[], &two, (&mut both, &go)).unwrap();
        assert!(both.used() < 2 * cost, "{} {cost}", both.used());
    }

    /// A long list of picks is read where there is a bevel to ask it of, a unit each: the bevel last in
    /// it, or not in it at all. With no round to carry it is not read.
    #[test]
    fn a_long_list_of_picks_is_paid_where_it_is_read() {
        const N: u32 = 300;
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let (b, round) = stock(cx);
        let (b, bevel) = chamfered(&b, Chamfer::Equal(mm(0.2)), cx);
        let absent: Vec<FaceId> = (0..N).map(|k| FaceId::from_raw(1000 + k)).collect();
        let last = [&absent[..], &[bevel]].concat();
        let go = Stop::new();
        let cost = |picks: &[FaceId], rounds: &[Carried]| {
            let mut all = Budget::new(u64::MAX);
            let out = collected(&b, picks, rounds, (&mut all, &go));
            (out, all.used())
        };
        let rounds = [round.clone()];
        let (found, few) = cost(&[], &rounds);
        assert_eq!(found.unwrap(), [bevel]);
        let (missed, many) = cost(&absent, &rounds);
        assert_eq!(missed.unwrap(), [bevel]);
        assert_eq!(many, few + u64::from(N));
        let (hit, late) = cost(&last, &rounds);
        assert!(format!("{hit:?}").contains("Supports"), "{hit:?}");
        assert!(late > u64::from(N));
        for (picks, whole) in [(&absent, many), (&last, late)] {
            for grant in 0..whole {
                let short = collected(&b, picks, &rounds, (&mut Budget::new(grant), &go));
                assert!(matches!(short, Err(OffsetError::Exhausted)), "{grant}");
            }
        }
        // a chamfer is no round that an end is sought on
        let flat = Carried {
            section: Section::Chord,
            ..round
        };
        let (none, idle) = cost(&last, &[flat]);
        assert!(none.unwrap().is_empty());
        assert_eq!(idle, 1);
        assert_eq!(cost(&last, &[]).1, 0);

        // stopped, or out of money, while the set is made: no more of the list is read, and no set kept
        for k in 1..=last.len() {
            let (mut at, mut read) = (None, 0);
            let ids = last.iter().copied().inspect(|_| read += 1);
            let (out, steps) = asked(
                |pay| once(&mut at, ids, pay).map(|set| set.len()),
                |s| (s.len() == k).then_some(OffsetError::Stopped),
            );
            assert!(matches!(out, Err(OffsetError::Stopped)));
            assert_eq!((read, steps.len()), (k, k));
            assert!(at.is_none());
        }
    }

    /// The bevel of the round and the lid itself, of two setbacks: that one is refused by its size.
    #[test]
    fn a_bevel_of_two_setbacks_is_refused() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let (b, round) = stock(cx);
        let two = Chamfer::Distances {
            first: mm(0.2),
            second: mm(0.1),
            along: round.face,
        };
        let (b, _) = chamfered(&b, two, cx);
        let out = collected(
            &b,
            &[],
            &[round],
            (&mut Budget::new(u64::MAX), &Stop::new()),
        );
        assert!(format!("{out:?}").contains("Size"), "{out:?}");
    }

    /// `b` with the straight trim of the face `on` that `pick` takes held as a spline of `n` spans along
    /// the same line.
    fn dense(b: &Brep, on: FaceId, edge: EdgeId, n: usize, doc: Document) -> Brep {
        let mut draft = b.edit();
        let rec = draft.face_mut(on).unwrap();
        let mut uses = rec.loops.iter_mut().flat_map(|l| &mut l.uses);
        let held = uses.find(|u| u.edge == edge).unwrap();
        let UseGeom::Pcurve { curve, interval } = &held.geom else {
            panic!()
        };
        assert!(matches!(curve, Curve2::Line(_)));
        let (a, w) = (interval.min(), interval.max() - interval.min());
        let at: Vec<f64> = (0..=n)
            .map(|k| {
                if k == n {
                    interval.max()
                } else {
                    a + w * k as f64 / n as f64
                }
            })
            .collect();
        let points = at.iter().map(|&t| {
            let p = curve.point(t);
            [p.x, p.y]
        });
        let points = points.collect();
        let knots = std::iter::once(a)
            .chain(at)
            .chain([interval.max()])
            .collect();
        let spline = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
        held.geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(spline.into()),
            interval: *interval,
        };
        draft.finish(&doc).unwrap().0
    }

    /// What `f` is asked to pay, step by step, and its result; `end` gives the error to end it with.
    fn asked<T>(
        f: impl FnOnce(&mut Pay<'_>) -> Result<T, OffsetError>,
        mut end: impl FnMut(&[usize]) -> Option<OffsetError>,
    ) -> (Result<T, OffsetError>, Vec<usize>) {
        let mut steps = Vec::new();
        let out = f(&mut |n| {
            steps.push(n);
            end(&steps).map_or(Ok(()), Err)
        });
        (out, steps)
    }

    fn definition(b: &Brep, id: FaceId) -> BlendSurface {
        let Surface::Procedural(p) = b.face(id).unwrap().surface() else {
            panic!()
        };
        let Definition::Blend(s) = p.definition() else {
            panic!()
        };
        s.clone()
    }

    /// The bevel's lid, its flat neighbour with the most edges, and a straight edge of it away from the
    /// bevel.
    fn lid_of(b: &Brep, bevel: FaceId) -> (FaceId, EdgeId) {
        let lid = b.face(bevel).unwrap().uses();
        let lid = lid
            .flat_map(|u| u.edge().fins().map(|n| b.face(n.face).unwrap()))
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .find(|f| f.uses().all(|u| u.edge().start().point().z > 5.))
            .unwrap();
        let far = |e: scx_brep::Edge<'_>| {
            [e.start().point(), e.end().point()]
                .iter()
                .all(|p| p.x < 1.)
        };
        let edge = lid
            .uses()
            .map(scx_brep::Use::edge)
            .find(|e| far(*e))
            .unwrap();
        (lid.id(), edge.id())
    }

    /// Four uses and a flat wall as before, one of the trims a spline of 10,000 spans: they are paid for
    /// before the face is asked for its box. A face with a net under it pays for them again where each
    /// trim is enclosed.
    #[test]
    fn a_dense_trim_beside_a_bevel_is_paid_before_it_is_read() {
        const N: usize = 10_000;
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let (b, _) = stock(cx);
        let (b, bevel) = chamfered(&b, Chamfer::Equal(mm(0.2)), cx);
        let s = definition(&b, bevel);
        let own = crate::read_nets::OwnSurfaces::new();
        let (lid, edge) = lid_of(&b, bevel);
        let read = |b: &Brep, end: &mut dyn FnMut(&[usize]) -> Option<OffsetError>| {
            asked(|pay| beside(b, &own, (bevel, &s), pay), end)
        };
        let (plain, few) = read(&b, &mut |_| None);
        let plain = plain.unwrap().unwrap();
        assert!(one_each(bevel, &plain).unwrap().is_some());

        let many = dense(&b, lid, edge, N, doc);
        // out of money at the trim's points: they are the last asked for, before its box or its run
        let (short, till) = read(&many, &mut |steps| {
            (steps.last() > Some(&N)).then_some(OffsetError::Exhausted)
        });
        assert!(matches!(short, Err(OffsetError::Exhausted)));
        assert_eq!(till.iter().filter(|&&n| n >= N).count(), 1);
        let (first, paid) = read(&many, &mut |_| None);
        assert_eq!(first.unwrap().unwrap(), plain);
        let (all, less) = (paid.iter().sum::<usize>(), few.iter().sum::<usize>());
        assert!(all >= less + N, "{all} {less}");

        let face = many.face(lid).unwrap();
        let (ran, twice) = asked(|pay| ran_over(face, pay), |_| None);
        assert!(ran.unwrap().is_some());
        // its control points in the outline, and its spans before it is enclosed
        assert!(twice.iter().filter(|&&n| n >= N).count() >= 2, "{twice:?}");
    }

    /// Ended at any step, reading what is beside a bevel does no more: no step is asked for after it.
    #[test]
    fn a_stop_inside_the_look_beside_a_bevel_ends_it() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let (b, _) = stock(cx);
        let (b, bevel) = chamfered(&b, Chamfer::Equal(mm(0.2)), cx);
        let s = definition(&b, bevel);
        let own = crate::read_nets::OwnSurfaces::new();
        let look = |pay: &mut Pay<'_>| beside(&b, &own, (bevel, &s), pay);
        let (_, steps) = asked(look, |_| None);
        assert!(steps.len() > 10);
        for k in 1..=steps.len() {
            let (out, made) = asked(look, |s| (s.len() == k).then_some(OffsetError::Stopped));
            assert!(matches!(out, Err(OffsetError::Stopped)), "{k}");
            assert_eq!(made, steps[..k]);
        }
    }

    /// A lid with many holes in it is paid for loop by loop: out of money at the third, the others are
    /// not looked at.
    #[test]
    fn a_wall_of_many_loops_is_paid_loop_by_loop() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let (mut b, _) = stock(cx);
        for k in 0..6 {
            let foot = Point3::new(1.5 + f64::from(k), 5., -5.);
            let at = Frame::new(foot, Vec3::Z, Vec3::X).unwrap();
            let pin = scx_make::cylinder(&at, mm(0.3), mm(30.), cx).unwrap().body;
            let cut = scx_boolean::boolean(&b, &pin, scx_boolean::BooleanOp::Subtract, cx);
            b = cut.unwrap().body;
        }
        let (b, bevel) = chamfered(&b, Chamfer::Equal(mm(0.2)), cx);
        let (lid, _) = lid_of(&b, bevel);
        let lid = b.face(lid).unwrap();
        assert_eq!(lid.loops().len(), 7);
        // a loop's uses, then the control points of each trim of it
        let outline: Vec<Vec<usize>> = (lid.loops())
            .map(|l| {
                let trims = l.uses().map(|u| match u.geom() {
                    UseGeom::Pcurve { curve, .. } => poles(curve),
                    UseGeom::Point(_) => panic!(),
                });
                std::iter::once(1 + l.len()).chain(trims).collect()
            })
            .collect();
        let till = outline[..2].concat().len() + 1;
        let (out, steps) = asked(
            |pay| paid::bounding_box(lid, pay),
            |steps| (steps.len() == till).then_some(OffsetError::Exhausted),
        );
        assert!(matches!(out, Err(OffsetError::Exhausted)));
        assert_eq!(steps, outline.concat()[..till]);
        assert_eq!(steps.last(), outline[2].first());
        // and read whole, every loop is
        let (whole, steps) = asked(|pay| paid::bounding_box(lid, pay), |_| None);
        assert!(whole.unwrap().is_some());
        assert!(steps.starts_with(&outline.concat()));
    }
}
