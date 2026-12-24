// Written for solidcorex. Apache-2.0.
//! A chamfer can end at the vertex where one support runs onto a
//! cylindrical round. Its triangular termination and the sloping
//! face both touch the same two supports. Take them off together
//! and distinguish their histories when the rails are put back.

use super::{AskSize, BlendWhy, Brep, Carried, Done, FaceId, OffsetError, Surface, unsupported};
use scx_brep::{EdgeId, EdgeShape, Origin, Origins};
use scx_curve::Curve;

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
pub(super) fn layers<'a>(body: &Brep, carried: &'a [Carried]) -> (&'a [Carried], &'a [Carried]) {
    if let [round, bevel] = carried
        && matches!(round.size, AskSize::Radius(_))
        && matches!(bevel.size, AskSize::Chamfer(_))
        && ends(body, bevel.face, bevel.supports)
            .iter()
            .any(|end| end.wall == round.face)
    {
        return (core::slice::from_ref(bevel), core::slice::from_ref(round));
    }
    (carried, &[])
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
        (super::Picks::Not, &std::collections::BTreeSet::new()),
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
