// Written for solidcorex. Apache-2.0.
//! A bevel on an oblique circular rim can cross the tangent seam
//! before reaching its end section. The strip on the flat is made
//! by the same ask on the rim, not by bevelling the straight edge.
use super::super::{
    AskSize, BlendWhy, Carried, Definition, OffsetError, OwnSurfaces, Route, Section, stored,
    unsupported,
};
use super::{End, across, end, joins_on};
use scx_brep::{Brep, Edge, FaceId, Origin, Origins, op::Done};
use scx_local::TANGENT_ANGLE;
use scx_surface::Surface;
use std::borrow::Cow;

struct Side {
    end: End,
    strip: Option<FaceId>,
}

pub(in crate::blends) struct Rim {
    face: FaceId,
    cap: FaceId,
    wall: FaceId,
    sides: [Side; 2],
}

fn panel(b: &Brep, id: FaceId) -> Option<([FaceId; 2], AskSize)> {
    let f = b.face(id)?;
    let Surface::Procedural(p) = f.surface() else {
        return None;
    };
    let Definition::Blend(s) = p.definition() else {
        return None;
    };
    if f.loops().len() != 1
        || f.uses().take(5).count() != 4
        || s.base().blend().section() != Section::Chord
    {
        return None;
    }
    let (on, size, _) = stored(b, &OwnSurfaces::new(), id, s).ok()??;
    Some((on, size))
}

fn rail(b: &Brep, id: FaceId, cap: FaceId) -> Option<Edge<'_>> {
    b.face(id)?
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| across(*e, id) == Some(cap))
}

fn read(b: &Brep, id: FaceId) -> Option<Rim> {
    let ([a, z], size) = panel(b, id)?;
    let (wall, cap) = match (b.face(a)?.surface(), b.face(z)?.surface()) {
        (Surface::Cylinder(_), Surface::Plane(_)) => (a, z),
        (Surface::Plane(_), Surface::Cylinder(_)) => (z, a),
        _ => return None,
    };
    let top = rail(b, id, cap)?;
    let mut sides = Vec::new();
    for u in b.face(id)?.uses() {
        let rib = u.edge();
        let other = across(rib, id)?;
        if other == wall || other == cap {
            continue;
        }
        if let Some(e) = end(b, (rib, other), top, [wall, cap], None) {
            sides.push(Side {
                end: e,
                strip: None,
            });
            continue;
        }
        let (on, other_size) = panel(b, other)?;
        if size != other_size || !on.contains(&cap) {
            return None;
        }
        let stop = on.into_iter().find(|&s| s != cap)?;
        let Surface::Plane(plane) = b.face(stop)?.surface() else {
            return None;
        };
        let Surface::Cylinder(cylinder) = b.face(wall)?.surface() else {
            return None;
        };
        // Both lower rails and the tangent seam end at this same vertex.
        let foot = [rib.start(), rib.end()]
            .into_iter()
            .find(|v| !top.ends().contains(&v.id()))?;
        if foot.edges().take(5).count() != 4
            || !joins_on(foot, wall, id)
            || !joins_on(foot, stop, other)
            || !joins_on(foot, wall, stop)
        {
            return None;
        }
        let axis = cylinder.frame().z().as_vec();
        let delta = foot.point() - cylinder.frame().origin();
        let normal = (delta - axis * delta.dot(axis)).normalized()?.as_vec();
        if normal.cross(plane.frame().z().as_vec()).length() > TANGENT_ANGLE {
            return None;
        }
        let upper = rail(b, other, cap)?;
        let last = b.face(other)?.uses().map(scx_brep::Use::edge).find(|e| {
            e.id() != rib.id() && e.id() != upper.id() && across(*e, other) != Some(stop)
        })?;
        let e = end(b, (last, across(last, other)?), upper, [stop, cap], None)?;
        // The sharp tip is on the continuation of that generator.
        // A separate bevel continuing along the flat must stay separate.
        if e.stop != stop || (e.at - foot.point()).cross(axis).length() > b.resolution().zone().mm()
        {
            return None;
        }
        sides.push(Side {
            end: e,
            strip: Some(other),
        });
    }
    let sides: [Side; 2] = sides.try_into().ok()?;
    if sides[0].end.stop == sides[1].end.stop {
        return None;
    }
    Some(Rim {
        face: id,
        cap,
        wall,
        sides,
    })
}

fn follows(c: &Carried) -> bool {
    c.section == Section::Chord
        && c.route == Route::Reblend
        && !c.picked
        && !c.linked
        && c.stretches.is_none()
}

pub(in crate::blends) fn rims(b: &Brep, layer: &[Carried]) -> Vec<Rim> {
    layer
        .iter()
        .filter(|c| follows(c))
        .filter_map(|c| {
            let rim = read(b, c.face)?;
            for strip in rim.sides.iter().filter_map(|s| s.strip) {
                if !layer
                    .iter()
                    .any(|d| d.face == strip && follows(d) && c.size == d.size)
                {
                    return None;
                }
            }
            Some(rim)
        })
        .collect()
}

pub(in crate::blends) fn include(
    b: &Brep,
    layer: &[Carried],
    picks: &[FaceId],
    gone: &mut Vec<FaceId>,
) -> Result<(), OffsetError> {
    for rim in rims(b, layer) {
        for side in rim.sides {
            if picks.contains(&side.end.face) {
                return Err(unsupported(rim.face, BlendWhy::Supports));
            }
            if !gone.contains(&side.end.face) {
                gone.push(side.end.face);
            }
        }
    }
    Ok(())
}

pub(in crate::blends) fn requests<'a>(layer: &'a [Carried], rims: &[Rim]) -> Cow<'a, [Carried]> {
    let mut keep = Cow::Borrowed(layer);
    for strip in rims
        .iter()
        .flat_map(|r| r.sides.iter().filter_map(|s| s.strip))
    {
        keep.to_mut().retain(|c| c.face != strip);
    }
    keep
}

impl Rim {
    pub(in crate::blends) fn restore<K>(
        &self,
        b: &Brep,
        out: &mut Done<K>,
    ) -> Result<(), OffsetError> {
        let bad = || unsupported(self.face, BlendWhy::Supports);
        let changes = &mut out.changes.faces;
        // A triangular end on the cylinder meets both supports too.
        // Match only the stored bevel among their common descendants.
        let mut found = changes
            .kept(self.face)
            .into_iter()
            .filter_map(|id| read(&out.body, id));
        let (Some(now), None) = (found.next(), found.next()) else {
            return Err(bad());
        };
        let mut pairs = vec![(self.face, now.face)];
        if !changes.kept(self.cap).contains(&now.cap)
            || !changes.kept(self.wall).contains(&now.wall)
        {
            return Err(bad());
        }
        let mut sides = Vec::from(now.sides);
        for old in &self.sides {
            let stops = changes.kept(old.end.stop);
            let mut found = sides
                .iter()
                .enumerate()
                .filter(|(_, s)| stops.contains(&s.end.stop));
            let (Some((i, _)), None) = (found.next(), found.next()) else {
                return Err(bad());
            };
            let new = sides.swap_remove(i);
            if old.strip.is_some() != new.strip.is_some() {
                return Err(bad());
            }
            for (from, to) in [(old.end.face, new.end.face)]
                .into_iter()
                .chain(old.strip.zip(new.strip))
            {
                pairs.push((from, to));
                let (_, origin) = changes
                    .created
                    .iter_mut()
                    .find(|(f, _)| *f == to)
                    .ok_or_else(bad)?;
                *origin = Origins::new(vec![Origin::Face(from)]);
                changes.split.retain_mut(|s| {
                    if s.from != from {
                        s.pieces.retain(|&f| f != to);
                    }
                    s.pieces.len() >= 2
                });
            }
        }
        // Match the rails and sections only once both incident faces
        // have their own names. Each pair bounds just one such edge.
        for (from, to) in pairs {
            let old = b.face(from).ok_or_else(bad)?;
            for u in out.body.face(to).ok_or_else(bad)?.uses() {
                let e = u.edge();
                let other = across(e, to).ok_or_else(bad)?;
                let mut mates = old
                    .uses()
                    .map(scx_brep::Use::edge)
                    .filter(|a| across(*a, from).is_some_and(|s| changes.kept(s).contains(&other)));
                let (Some(source), None) = (mates.next(), mates.next()) else {
                    return Err(bad());
                };
                if let Some((_, origin)) = out
                    .changes
                    .edges
                    .created
                    .iter_mut()
                    .find(|(edge, _)| *edge == e.id())
                {
                    *origin = Origins::new(vec![Origin::Edge(source.id())]);
                } else if !out.changes.edges.kept(source.id()).contains(&e.id()) {
                    return Err(bad());
                }
            }
        }
        Ok(())
    }
}

/// A side move carries its tangent round. The bevel on the round's
/// end then loses a rail too, even if neither of its supports was
/// picked directly. Include the whole bevel, never just its runout.
pub(in crate::blends) fn collect(
    b: &Brep,
    picks: &[FaceId],
    layer: &mut Vec<Carried>,
) -> Result<(), OffsetError> {
    let mut add: Vec<Carried> = Vec::new();
    for round in layer.iter() {
        if round.section != Section::Circle || round.route != Route::Reblend || round.picked {
            continue;
        }
        let Some(wall) = b.face(round.face) else {
            continue;
        };
        if !matches!(wall.surface(), Surface::Cylinder(_)) {
            continue;
        }
        for u in wall.uses() {
            let Some(id) = across(u.edge(), round.face) else {
                continue;
            };
            let Some(rim) = read(b, id) else { continue };
            if rim.wall != round.face
                || !rim
                    .sides
                    .iter()
                    .all(|s| round.supports.contains(&s.end.stop))
            {
                continue;
            }
            for face in std::iter::once(id).chain(rim.sides.iter().filter_map(|s| s.strip)) {
                if picks.contains(&face) {
                    return Err(unsupported(face, BlendWhy::Supports));
                }
                if let Some(c) = layer.iter().chain(&add).find(|c| c.face == face) {
                    if !follows(c) {
                        return Err(unsupported(face, BlendWhy::Supports));
                    }
                    continue;
                }
                let (supports, size) =
                    panel(b, face).ok_or_else(|| unsupported(face, BlendWhy::Supports))?;
                add.push(Carried {
                    face,
                    supports,
                    size,
                    section: Section::Chord,
                    route: Route::Reblend,
                    linked: false,
                    picked: false,
                    stretches: None,
                });
            }
        }
    }
    layer.extend(add);
    Ok(())
}

/// A strip on a tangent flat belongs in the same layer as its rim
/// panel. It also depends on the cylinder, though it only meets the
/// cylinder at a vertex.
pub(in crate::blends) fn dependencies(b: &Brep, layer: &[Carried]) -> Vec<(FaceId, FaceId)> {
    if !layer.iter().any(|c| c.section == Section::Circle)
        || layer.iter().filter(|c| follows(c)).take(2).count() < 2
    {
        return Vec::new();
    }
    let mut links = Vec::new();
    for rim in rims(b, layer) {
        links.extend(
            rim.sides
                .iter()
                .filter_map(|s| s.strip.map(|f| (f, rim.wall))),
        );
    }
    links
}
