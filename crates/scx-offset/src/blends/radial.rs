// Written for solidcorex. Apache-2.0.
//! A round on part of a circular rim may end on its own meridian,
//! even where another plane has cut part of the end away. This is
//! a separate face from the stop. Under a tilt the round can
//! become a stored blend with a spline section, the flat reaching
//! the stop only at a vertex. In either case all of its boundary
//! has to fit inside the extended supports and stop. A sector wall
//! or a flat cut again by another feature must stay.

pub(super) mod chord;
use scx_brep::{Brep, Edge, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_local::{TANGENT_ANGLE, covers, outward_normal};
use scx_num::vector3d::Point3;
use scx_surface::Surface;

pub(super) struct End {
    pub face: FaceId,
    stop: FaceId,
    cap: FaceId,
    pub at: Point3,
    pub clear: f64,
}

fn across(e: Edge<'_>, id: FaceId) -> Option<FaceId> {
    let mut fins = e.fins();
    let (a, z) = (fins.next()?.face, fins.next()?.face);
    if fins.next().is_some() || a == z {
        return None;
    }
    if a == id {
        Some(z)
    } else if z == id {
        Some(a)
    } else {
        None
    }
}

// Only the outside quarter of a ring torus with both circular
// contacts. There are at most two edges per end (section and cut).
pub(super) fn ends(b: &Brep, id: FaceId) -> Vec<End> {
    rim(b, id).unwrap_or_default()
}

fn rim(b: &Brep, id: FaceId) -> Option<Vec<End>> {
    let f = b.face(id)?;
    if !matches!(f.surface(), Surface::Torus(_) | Surface::Procedural(_))
        || f.loops().len() != 1
        || f.uses().take(7).count() > 6
    {
        return None;
    }
    if let Surface::Procedural(p) = f.surface() {
        let super::Definition::Blend(s) = p.definition() else {
            return None;
        };
        let blend = s.base().blend();
        if blend.section() != super::Section::Circle
            || !matches!(blend.size(), super::Size::Constant(_))
        {
            return None;
        }
        let sections: Vec<_> = f
            .uses()
            .filter_map(|u| {
                let e = u.edge();
                let g = across(e, id)?;
                let side = b.face(g)?;
                (matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Nurbs(_),
                        ..
                    }
                ) && matches!(side.surface(), Surface::Plane(_))
                    && side.uses().take(4).count() == 3)
                    .then_some((e, g))
            })
            .collect();
        if sections.is_empty() {
            return None;
        }
        let on = super::supports_of(b, &super::OwnSurfaces::new(), id, s).ok()??;
        let [a, z] = on;
        let (wall, cap) = match (b.face(a)?.surface(), b.face(z)?.surface()) {
            (Surface::Cylinder(_), Surface::Plane(_)) => (a, z),
            (Surface::Plane(_), Surface::Cylinder(_)) => (z, a),
            _ => return None,
        };
        let rail = f
            .uses()
            .map(scx_brep::Use::edge)
            .find(|e| across(*e, id) == Some(cap))?;
        return Some(
            sections
                .into_iter()
                .filter_map(|side| end(b, side, rail, [wall, cap], None))
                .collect(),
        );
    }
    let Surface::Torus(t) = f.surface() else {
        return None;
    };
    if t.major() <= t.minor() {
        return None;
    }
    let (major, r) = (t.major().mm(), t.minor().mm());
    let o = t.frame().origin();
    let axis = t.frame().z().as_vec();
    let zone = b.resolution().zone().mm();
    let mut wall = None;
    let mut cap = None;
    let mut sections = Vec::new();
    for u in f.uses() {
        let e = u.edge();
        let other = across(e, id)?;
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = e.shape()
        else {
            continue;
        };
        let n = c.frame().z().as_vec();
        let centre = c.frame().origin();
        if n.dot(axis).abs() <= TANGENT_ANGLE && (c.radius().mm() - r).abs() <= zone {
            sections.push((e, other));
            continue;
        }
        if n.cross(axis).length() > TANGENT_ANGLE {
            continue;
        }
        match b.face(other)?.surface() {
            Surface::Cylinder(k)
                if (k.radius().mm() - major - r).abs() <= zone
                    && (c.radius().mm() - major - r).abs() <= zone
                    && centre.distance(o) <= zone
                    && k.frame().z().as_vec().cross(axis).length() <= TANGENT_ANGLE
                    && (k.frame().origin() - o).cross(axis).length() <= zone =>
            {
                let (p, out) = outward_normal(b, other)?;
                if out.dot(p - o.to_vec()) <= 0. || wall.replace(other).is_some() {
                    return None;
                }
            }
            Surface::Plane(_) if (c.radius().mm() - major).abs() <= zone => {
                let up = outward_normal(b, other)?.1;
                if up.cross(axis).length() > TANGENT_ANGLE
                    || centre.distance(o + up * r) > zone
                    || cap.replace((other, e)).is_some()
                {
                    return None;
                }
            }
            _ => {}
        }
    }
    let (cap, rail) = cap?;
    let wall = wall?;
    if sections.is_empty()
        || sections.len() > 2
        || outward_normal(b, id)?.1.dot(outward_normal(b, cap)?.1) <= 0.
    {
        return None;
    }
    Some(
        sections
            .into_iter()
            .filter_map(|side| end(b, side, rail, [wall, cap], Some(o)))
            .collect(),
    )
}

fn joins_on(v: scx_brep::Vertex<'_>, a: FaceId, z: FaceId) -> bool {
    v.edges().any(|e| across(e, a) == Some(z))
}

fn end(
    b: &Brep,
    (arc, id): (Edge<'_>, FaceId),
    rail: Edge<'_>,
    [wall, cap]: [FaceId; 2],
    origin: Option<Point3>,
) -> Option<End> {
    let f = b.face(id)?;
    let Surface::Plane(pl) = f.surface() else {
        return None;
    };
    if f.loops().len() != 1 || f.uses().take(4).count() != 3 {
        return None;
    }
    let n = pl.frame().z().as_vec();
    let zone = b.resolution().zone().mm();
    let mut radius = None;
    let mut side = None;
    for u in f.uses() {
        let e = u.edge();
        if e.id() == arc.id() {
            continue;
        }
        let other = across(e, id)?;
        match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } if other == cap => radius = Some(e),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } if matches!(b.face(other)?.surface(), Surface::Plane(_)) => side = Some((e, other)),
            EdgeShape::Curve {
                curve: Curve::Ellipse(_),
                ..
            } if other == wall && origin.is_none() => side = Some((e, other)),
            _ => return None,
        }
    }
    let radius = radius?;
    let (side, over) = side?;
    // At A the stop either clips the round itself or meets the
    // wall on the rail. At the tip P it must go on along the cap.
    let a = [side.start(), side.end()]
        .into_iter()
        .find(|v| arc.ends().contains(&v.id()))?;
    let p = [side.start(), side.end()]
        .into_iter()
        .find(|v| radius.ends().contains(&v.id()))?;
    let foot = [radius.start(), radius.end()]
        .into_iter()
        .find(|v| rail.ends().contains(&v.id()) && arc.ends().contains(&v.id()))?;
    let round = across(arc, id)?;
    let at = p.point();
    let stop = if over == wall && matches!(b.face(wall)?.surface(), Surface::Cylinder(_)) {
        // After a tilt the cylinder may lie between the section
        // and the stop. Only the tip still touches the stop.
        if p.edges().take(5).count() != 4 || a.edges().take(4).count() != 3 {
            return None;
        }
        let s = p
            .edges()
            .find_map(|e| across(e, cap).filter(|g| *g != id && *g != wall))?;
        if !matches!(b.face(s)?.surface(), Surface::Plane(_)) || !joins_on(p, wall, s) {
            return None;
        }
        s
    } else {
        let clipped = match a.edges().take(5).count() {
            3 => joins_on(a, over, round),
            4 => joins_on(a, over, wall) && joins_on(a, wall, round),
            _ => false,
        };
        if !clipped || p.edges().take(4).count() != 3 || !joins_on(p, over, cap) {
            return None;
        }
        over
    };
    if foot.edges().take(4).count() != 3 {
        return None;
    }
    let mut hull = vec![at, a.point(), foot.point()];
    if let Some(origin) = origin {
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = arc.shape()
        else {
            return None;
        };
        if interval.max() - interval.min() > std::f64::consts::FRAC_PI_2 + TANGENT_ANGLE
            || n.cross(c.frame().z().as_vec()).length() > TANGENT_ANGLE
            || n.dot(origin - pl.frame().origin()).abs() > zone
        {
            return None;
        }
        let centre = c.frame().origin();
        let radial = (centre - origin).normalized()?.as_vec();
        let up = outward_normal(b, cap)?.1;
        let r = c.radius().mm();
        let run = (at - foot.point()).dot(radial);
        if run <= zone
            || (foot.point() + radial * run).distance(at) > zone
            || (centre + up * r).distance(foot.point()) > zone
            || (a.point() - centre).dot(radial) <= zone
            || (a.point() - centre).dot(up) < -zone
        {
            return None;
        }
        // The short arc is inside the triangle formed by its chord
        // and its endpoint tangents. Prove coverage of that triangle
        // too, rather than testing just the three vertices of the face.
        let x = (a.point() - centre).normalized()?.as_vec();
        let y = (foot.point() - centre).normalized()?.as_vec();
        let apex = centre + (x + y) * (r / (1. + x.dot(y)));
        hull.push(apex);
    } else {
        // A stored blend has its own end sections. Require both
        // feet of the same end unless the stop cuts a section short.
        let surface = b.face(round)?.surface();
        // A reversed placement can give the section a negative
        // parameter range. Read the placed surface's domain.
        let scx_num::domain::ParamDomain::Bounded(v) = surface.domain().v else {
            return None;
        };
        let section = b.face(round)?.uses().find(|u| u.edge().id() == arc.id())?;
        let scx_brep::UseGeom::Pcurve { curve, interval } = section.geom() else {
            return None;
        };
        let [lo, hi] = [interval.min(), interval.max()].map(|t| curve.point(t));
        let [lo, hi] = if lo.y < hi.y { [lo, hi] } else { [hi, lo] };
        let l = surface.point(scx_num::vector2d::Point2::new(lo.x, v.min()));
        let h = surface.point(scx_num::vector2d::Point2::new(hi.x, v.max()));
        let full = [(l, h), (h, l)]
            .into_iter()
            .any(|(x, y)| x.distance(a.point()) <= zone && y.distance(foot.point()) <= zone);
        let EdgeShape::Curve {
            curve: Curve::Nurbs(k),
            interval: span,
        } = arc.shape()
        else {
            return None;
        };
        if k.weights().is_some_and(|w| w.iter().any(|&v| v <= 0.)) {
            return None;
        }
        let piece;
        let points = if full {
            k.points()
        } else {
            // At a crest the cap-side foot is still on the rail, but
            // the stop cuts the section before its wall-side foot.
            // Only a constant-u section meeting the stop's own cut
            // can end this way. Bound just that piece by subdivision.
            if over == wall
                || !joins_on(a, stop, round)
                || !matches!(curve, scx_curve::Curve2::Line(_))
                || lo.x != hi.x
                || ![(l, lo, hi), (h, hi, lo)]
                    .into_iter()
                    .any(|(end, near, far)| {
                        end.distance(foot.point()) <= zone
                            && surface.point(near).distance(foot.point()) <= zone
                            && surface.point(far).distance(a.point()) <= zone
                    })
            {
                return None;
            }
            piece = if span.min() == k.domain().min() {
                k.split(span.max()).ok()?.0
            } else if span.max() == k.domain().max() {
                k.split(span.min()).ok()?.1
            } else {
                return None;
            };
            piece.points()
        };
        hull.extend(points.iter().map(|&[x, y, z]| Point3::new(x, y, z)));
    }
    if covers(b, wall, &hull, at) != Some(true) {
        return None;
    }
    if let EdgeShape::Curve {
        curve: curve @ Curve::Ellipse(el),
        interval,
    } = side.shape()
    {
        // This edge already lies on the cylinder. Bound it against
        // the two planes with its endpoint tangents.
        let half = (interval.max() - interval.min()) * 0.5;
        if half >= std::f64::consts::FRAC_PI_2 {
            return None;
        }
        let o = el.frame().origin();
        hull.push(o + (curve.point(interval.min() + half) - o) * (1. / scx_num::fmath::cos(half)));
    }
    if ![cap, stop]
        .into_iter()
        .all(|s| covers(b, s, &hull, at) == Some(true))
    {
        return None;
    }
    Some(End {
        face: id,
        stop,
        cap,
        at,
        clear: (at - pl.frame().origin()).dot(n).abs(),
    })
}

/// An end may touch its stop only at the tip after a tilt. Name it
/// only on a unique match in both directions, on that same stop and cap.
pub(super) fn name<K>(body: &Brep, carried: &[super::Carried], out: &mut scx_brep::op::Done<K>) {
    let changes = &mut out.changes.faces;
    let mut matched = std::collections::BTreeMap::new();
    for c in carried {
        let old = ends(body, c.face);
        if old.is_empty() {
            continue;
        }
        let now = changes
            .kept(c.face)
            .into_iter()
            .flat_map(|id| ends(&out.body, id))
            .collect::<Vec<_>>();
        for before in old {
            let stops = changes.kept(before.stop);
            let caps = changes.kept(before.cap);
            let mut found = now
                .iter()
                .filter(|n| stops.contains(&n.stop) && caps.contains(&n.cap));
            if let (Some(after), None) = (found.next(), found.next()) {
                matched
                    .entry(after.face)
                    .and_modify(|v| *v = None)
                    .or_insert(Some(before.face));
            }
        }
    }
    if !matched.is_empty() {
        for (f, origins) in &mut changes.created {
            if let Some(Some(old)) = matched.get(f) {
                *origins = scx_brep::Origins::new(vec![scx_brep::Origin::Face(*old)]);
            }
        }
    }
}
