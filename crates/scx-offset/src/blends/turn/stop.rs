// Written for solidcorex. Apache-2.0.
//! A chamfer can end at the vertex where one support runs onto a
//! cylindrical round. Its triangular termination and the sloping
//! face both touch the same two supports. Take them off together
//! and distinguish their histories when the rails are put back.

use super::{AskSize, BlendWhy, Brep, Carried, Done, FaceId, OffsetError, Surface, unsupported};
use scx_brep::{EdgeId, EdgeShape, Origin, Origins};
use scx_curve::Curve;
use std::borrow::Cow;
use std::collections::BTreeSet;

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

pub(super) fn restore<K>(b: &Brep, c: &Carried, out: &mut Done<K>) -> Result<(), OffsetError> {
    if !matches!(c.size, AskSize::Chamfer(_)) {
        return Ok(());
    }
    let old = ends(b, c.face, c.supports);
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

// When the adjacent round must follow too, its rail defines the
// stopping vertex. Restore that round before laying out the bevel.
pub(super) struct Layers<'a> {
    pub(super) outer: Cow<'a, [Carried]>,
    pub(super) middle: Vec<Carried>,
    pub(super) inner: Cow<'a, [Carried]>,
}

pub(super) fn layers<'a>(body: &Brep, carried: &'a [Carried]) -> Layers<'a> {
    if let [round, bevel] = carried
        && matches!(round.size, AskSize::Radius(_))
        && matches!(bevel.size, AskSize::Chamfer(_))
        && ends(body, bevel.face, bevel.supports)
            .iter()
            .any(|end| end.wall == round.face)
    {
        return Layers {
            outer: Cow::Borrowed(core::slice::from_ref(bevel)),
            middle: Vec::new(),
            inner: Cow::Borrowed(core::slice::from_ref(round)),
        };
    }
    // A stored blend can sit on a round that follows the same edit. Taking
    // both off in one pass loses the edge between the round and the other
    // support. Peel the dependent faces first, then reblend in reverse.
    // A named chamfer can also stop on the round. Its other two
    // supports are planar, but it needs the end of the cylinder
    // before its trim or its triangular termination can be rebuilt.
    if carried.len() > 1
        && carried.iter().any(|c| {
            matches!(c.size, AskSize::Chamfer(_))
                || matches!(
                    body.face(c.face).map(scx_brep::Face::surface),
                    Some(Surface::Procedural(_) | Surface::Cone(_))
                )
        })
    {
        let depends = |c: &Carried, ids: &BTreeSet<FaceId>| {
            let round = |id: FaceId| {
                ids.contains(&id)
                    && matches!(
                        body.face(id).map(scx_brep::Face::surface),
                        Some(Surface::Cylinder(_))
                    )
            };
            if c.supports.iter().any(|&f| f != c.face && ids.contains(&f)) {
                return true;
            }
            if !matches!(c.size, AskSize::Chamfer(_)) {
                return false;
            }
            ends(body, c.face, c.supports)
                .iter()
                .any(|end| round(end.wall))
                || body.face(c.face).is_some_and(|face| {
                    face.uses().any(|u| {
                        let edge = u.edge();
                        matches!(
                            edge.shape(),
                            EdgeShape::Curve {
                                curve: Curve::Circle(_) | Curve::Ellipse(_),
                                ..
                            }
                        ) && edge.fins().any(|fin| round(fin.face))
                    })
                })
        };
        // A chamfer can stop on a round whose own support is a
        // carried bevel. Use the same dependency rule at every depth,
        // including stops that are not among the two support planes.
        let above = |ids: &BTreeSet<FaceId>| -> BTreeSet<FaceId> {
            carried
                .iter()
                .filter(|c| depends(c, ids))
                .map(|c| c.face)
                .collect()
        };
        let top = above(&carried.iter().map(|c| c.face).collect());
        if !top.is_empty() {
            let tips = above(&top);
            // Only peel independent groups. Leave cycles and deeper
            // chains to the ordinary joint rebuild.
            if tips.is_empty() || !carried.iter().any(|c| depends(c, &tips)) {
                let (nested, inner): (Vec<_>, Vec<_>) =
                    carried.iter().cloned().partition(|c| top.contains(&c.face));
                let (outer, middle) = if tips.is_empty() {
                    (nested, Vec::new())
                } else {
                    nested.into_iter().partition(|c| tips.contains(&c.face))
                };
                return Layers {
                    outer: Cow::Owned(outer),
                    middle,
                    inner: Cow::Owned(inner),
                };
            }
        }
    }
    Layers {
        outer: Cow::Borrowed(carried),
        middle: Vec::new(),
        inner: Cow::Borrowed(&[]),
    }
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

/// A normal end bevel has no stored blend definition. Only consider
/// the circular ends of the cylindrical rounds already being carried.
pub(super) fn collect_bevels(b: &Brep, picks: &[FaceId], carried: &mut Vec<Carried>) {
    let mut ends = Vec::new();
    for round in carried.iter() {
        let Some(wall) = b.face(round.face) else {
            continue;
        };
        if !matches!(wall.surface(), Surface::Cylinder(_))
            || round.section != super::Section::Circle
        {
            continue;
        }
        for u in wall.uses() {
            let edge = u.edge();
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
                && let Some(end) = end_bevel(b, round, other.face)
                && !picks.contains(&end.face)
                && !carried.iter().any(|c| c.face == end.face)
            {
                ends.push(end);
            }
        }
    }
    carried.extend(ends);
}

/// At a normal cut across a round, an equal setback bevel reduces
/// to a cone. Its arcs are on the round and the end plane. Its two
/// hyperbolas must run on the same two walls as the round.
fn end_bevel(b: &Brep, round: &Carried, id: FaceId) -> Option<Carried> {
    let patch = b.face(id)?;
    let Surface::Cone(cone) = patch.surface() else {
        return None;
    };
    let Surface::Cylinder(cyl) = b.face(round.face)?.surface() else {
        return None;
    };
    let zone = b.resolution().zone().mm();
    let axis = cyl.frame().z().as_vec();
    let on_axis =
        |p: scx_num::vector3d::Point3| (p - cyl.frame().origin()).cross(axis).length() <= zone;
    if patch.loops().len() != 1
        || patch.uses().take(5).count() != 4
        || (cone.slope().abs() - 1.).abs() > scx_local::TANGENT_ANGLE
        || !on_axis(cone.frame().origin())
        || axis.cross(cone.frame().z().as_vec()).length() > scx_local::TANGENT_ANGLE
    {
        return None;
    }
    let mut near = None;
    let mut far = None;
    let mut sides = [false; 2];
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
            if !matches!(curve, Curve::Hyperbola(_))
                || !matches!(b.face(other)?.surface(), Surface::Plane(_))
            {
                return None;
            }
            *sides.get_mut(i)? = true;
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
    if sides != [true, true] || d <= zone || (radius - cyl.radius().mm() - d).abs() > zone {
        return None;
    }
    // At a right angle the setback is the ball radius. Preserve it
    // just like a stored chord when a tilt changes the wedge.
    Some(Carried {
        face: id,
        supports: [round.face, cap],
        size: AskSize::Radius(super::Length::from_mm(d)),
        section: super::Section::Chord,
        route: super::super::Route::Reblend,
        linked: false,
        picked: false,
        stretches: None,
    })
}
