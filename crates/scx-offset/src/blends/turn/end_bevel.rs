// Written for solidcorex. Apache-2.0.
//! The bevel of the end arc of a cylindrical round. Its two small
//! radial faces have no area once the cylinder meets the cap again.
//! They are not tangent extensions of the round: their edges continue
//! its two tangent rails, not its surface.
//!
//! So a pick of the bevel takes them too, and says so, one
//! [`WarningKind::FaceUsedUp`] each.
//!
//! **What is shown of an end first, each by itself ([`end`]).** Its
//! three edges are straight and its corners are A on the round, B on
//! the cap nearer the axis, and P, A moved along the axis onto the cap:
//! the original end point of the round's rail.
//! So none is farther from the axis than the round's radius, or past the
//! cap ([`covers`]), and as both bounds are convex the whole flat lies
//! within the round run on to the cap. The bevel is on one side of it and the
//! material behind the tangent wall on the other: filled, no part of it
//! is on the skin. A plane through the axis alone would not do, as a
//! triangle on it can reach past the round or the cap.
//!
//! An end not shown to go so (a hole or an edge more of its own, a
//! corner elsewhere) is not taken, nor is the other one. Where the heal
//! then fails there, the refusal names it.

use scx_brep::op::{Done, Mm, Warning, WarningKind};
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, FaceId};
use scx_curve::Curve;
use scx_local::{
    DeleteRefusal, DeleteUnsupported, Deleted, LocalCause, LocalError, LocalRefusal, TANGENT_ANGLE,
    covers, outward_normal,
};
use scx_num::vector3d::Point3;
use scx_surface::Surface;

fn across(edge: Edge<'_>, from: FaceId) -> Option<FaceId> {
    if edge.fins().len() != 2 {
        return None;
    }
    Some(edge.fins().find(|f| f.face != from)?.face)
}

fn line(edge: Edge<'_>) -> bool {
    matches!(
        edge.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    )
}

/// An end the pick takes with it.
struct Taken {
    face: FaceId,
    /// Its corner on the cap and the tangent wall: the original end
    /// point of the round's rail, before the bevel. The healed body
    /// closes over it here, with the round's arc or, where the round
    /// goes too, with the sharp edge.
    at: Point3,
    /// How far `at` is from the end's plane.
    clear: f64,
}

/// What a selection holds besides the faces picked.
#[derive(Default)]
pub(super) struct Ends {
    taken: Vec<Taken>,
    /// Flats not shown to go, each with its bevel.
    kept: Vec<(FaceId, FaceId)>,
}

struct Rim<'a> {
    edge: Edge<'a>,
    on: FaceId,
    center: Point3,
    radius: f64,
}

// In a meridian plane the bevel joins A on the cylinder to B on
// the cap. The third vertex P must be A projected onto the cap,
// with AP continuing the round's rail and BP a radius of the cap.
fn end(
    body: &Brep,
    side: (EdgeId, FaceId),
    wall: &Rim<'_>,
    cap: &Rim<'_>,
) -> Option<(FaceId, Taken)> {
    let (base, id) = side;
    let face = body.face(id)?;
    let Surface::Plane(plane) = face.surface() else {
        return None;
    };
    if face.loops().len() != 1 || face.uses().take(4).count() != 3 {
        return None;
    }
    let mut rail = None;
    let mut radius = None;
    for u in face.uses() {
        let e = u.edge();
        if e.id() == base {
            continue;
        }
        if !line(e) {
            return None;
        }
        let other = across(e, id)?;
        if other == cap.on {
            radius = Some(e);
        } else {
            rail = Some((e, other));
        }
    }
    let (ap, tangent) = rail?;
    if !matches!(body.face(tangent)?.surface(), Surface::Plane(_)) {
        return None;
    }
    let bp = radius?;
    let a = [ap.start(), ap.end()]
        .into_iter()
        .find(|v| wall.edge.ends().contains(&v.id()))?;
    let b = [bp.start(), bp.end()]
        .into_iter()
        .find(|v| cap.edge.ends().contains(&v.id()))?;
    let p = [ap.start(), ap.end()]
        .into_iter()
        .find(|v| bp.ends().contains(&v.id()))?;
    let axis = cap.center - wall.center;
    let radial = (a.point() - wall.center).normalized()?.as_vec();
    let zone = body.resolution().zone().mm();
    let n = plane.frame().z().as_vec();
    if p.point().distance(a.point() + axis) > zone
        || b.point().distance(cap.center + radial * cap.radius) > zone
        || (outward_normal(body, tangent)?.1 - radial).length() > TANGENT_ANGLE
        || n.dot(radial).abs() > TANGENT_ANGLE
        || n.dot(axis.normalized()?.as_vec()).abs() > TANGENT_ANGLE
    {
        return None;
    }
    // No intervening feature. At A the tangent wall runs back
    // along the cylinder. At P it meets the cap directly.
    let joins = |e: Edge<'_>, other| {
        line(e) && e.fins().any(|f| f.face == tangent) && across(e, tangent) == Some(other)
    };
    if a.edges().take(5).count() != 4
        || b.edges().take(4).count() != 3
        || p.edges().take(4).count() != 3
        || !p.edges().any(|e| joins(e, cap.on))
        || !a.edges().any(|e| {
            joins(e, wall.on)
                && [e.start(), e.end()]
                    .into_iter()
                    .any(|v| (v.point() - a.point()).dot(axis) < 0.)
        })
    {
        return None;
    }
    let at = p.point();
    let corners = [a, b, p].map(scx_brep::Vertex::point);
    if ![wall.on, cap.on]
        .iter()
        .all(|&on| covers(body, on, &corners, at) == Some(true))
    {
        return None;
    }
    let clear = (at - plane.frame().origin()).dot(n).abs();
    let face = id;
    Some((tangent, Taken { face, at, clear }))
}

/// Whether the flat face `id` stands where an end does: off the round.
/// A side that shares an edge with the round (a sector's flat side)
/// runs on with it and is no end.
fn off_round(body: &Brep, id: FaceId, wall: &Rim<'_>) -> Option<bool> {
    let face = body.face(id)?;
    let flat = matches!(face.surface(), Surface::Plane(_));
    Some(flat && face.uses().all(|u| across(u.edge(), id) != Some(wall.on)))
}

/// The two ends of the bevel `id` where both are shown to go with it,
/// else what stands in their places and is not.
fn ends(body: &Brep, id: FaceId) -> Option<Ends> {
    let face = body.face(id)?;
    let Surface::Cone(c) = face.surface() else {
        return None;
    };
    if face.loops().len() != 1 || face.uses().take(5).count() != 4 {
        return None;
    }
    let axis = c.frame().z().as_vec();
    let zone = body.resolution().zone().mm();
    let on_axis = |p: Point3| (p - c.frame().origin()).cross(axis).length() <= zone;
    let parallel = |n| axis.cross(n).length() <= TANGENT_ANGLE;
    let mut wall = None;
    let mut cap = None;
    let mut sides = Vec::new();
    for u in face.uses() {
        let edge = u.edge();
        let on = across(edge, id)?;
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return None;
        };
        match curve {
            Curve::Line(_) => sides.push((edge.id(), on)),
            Curve::Circle(arc) => {
                let rim = Rim {
                    edge,
                    on,
                    center: arc.frame().origin(),
                    radius: arc.radius().mm(),
                };
                if !on_axis(rim.center) || !parallel(arc.frame().z().as_vec()) {
                    return None;
                }
                match body.face(on)?.surface() {
                    Surface::Cylinder(k)
                        if parallel(k.frame().z().as_vec())
                            && on_axis(k.frame().origin())
                            && (k.radius().mm() - rim.radius).abs() <= zone =>
                    {
                        wall = Some(rim);
                    }
                    Surface::Plane(pl) if parallel(pl.frame().z().as_vec()) => cap = Some(rim),
                    _ => return None,
                }
            }
            _ => return None,
        }
    }
    let (wall, cap) = (wall?, cap?);
    let &[left, right] = sides.as_slice() else {
        return None;
    };
    let rise = cap.center - wall.center;
    let inset = wall.radius - cap.radius;
    let normal = outward_normal(body, cap.on)?.1;
    let outside = |f| {
        let (p, n) = outward_normal(body, f)?;
        let v = p - wall.center.to_vec();
        (n.dot(v - axis * v.dot(axis)) > 0.).then_some(n)
    };
    outside(wall.on)?;
    if rise.dot(normal) <= zone
        || inset <= zone
        || (rise.length() * c.slope().abs() - inset).abs() > zone
        || outside(id)?.dot(normal) <= 0.
        || left.1 == right.1
    {
        return None;
    }
    let found = [left, right].map(|side| (side.1, end(body, side, &wall, &cap)));
    if let [(_, Some((on, first))), (_, Some((other, second)))] = found {
        return (on != other).then(|| Ends {
            taken: vec![first, second],
            kept: Vec::new(),
        });
    }
    let mut kept = Vec::new();
    for (side, shown) in found {
        if shown.is_none() && off_round(body, side, &wall)? {
            kept.push((side, id));
        }
    }
    Some(Ends {
        taken: Vec::new(),
        kept,
    })
}

/// Take proved rim sections and pairs of proved bevel ends. Explicitly picked ends
/// stay in their original positions in the selection, and are not
/// among the ends given back.
pub(super) fn include(
    body: &Brep,
    picks: &mut Vec<FaceId>,
    stop: &scx_num::budget::Stop,
) -> Result<Ends, super::OffsetError> {
    let mut all = Ends::default();
    for &id in picks.iter() {
        if stop.is_set() {
            return Err(super::OffsetError::Stopped);
        }
        for end in super::super::radial::ends(body, id) {
            all.taken.push(Taken {
                face: end.face,
                at: end.at,
                clear: end.clear,
            });
        }
        if let Some(mut found) = ends(body, id) {
            all.taken.append(&mut found.taken);
            all.kept.append(&mut found.kept);
        }
    }
    let picked: std::collections::BTreeSet<FaceId> = picks.iter().copied().collect();
    all.taken.sort_by_key(|t| t.face);
    all.taken.dedup_by_key(|t| t.face);
    all.taken.retain(|t| !picked.contains(&t.face));
    all.kept.retain(|(face, _)| !picked.contains(face));
    picks.extend(all.taken.iter().map(|t| t.face));
    Ok(all)
}

impl Ends {
    /// The healed body with every end taken said.
    pub(super) fn say(&self, mut done: Done<Deleted>) -> Done<Deleted> {
        let warnings = &mut done.report.warnings;
        warnings.extend(self.taken.iter().map(|t| Warning {
            entity: Entity::Face(t.face),
            kind: WarningKind::FaceUsedUp {
                at: [t.at.x, t.at.y, t.at.z].map(Mm::new),
                after: None,
                clear: Some(Mm::new(t.clear)),
                others: 0,
            },
        }));
        warnings.sort();
        done
    }

    /// `error`, or the refusal that names the end which stopped the
    /// heal: the gap failed at a corner of that end's bevel, or did
    /// not close round it.
    pub(super) fn name(&self, body: &Brep, error: LocalError) -> LocalError {
        let at_fault = |&&(_, by): &&(FaceId, FaceId)| match &error {
            LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::Junction { vertex })) => {
                body.face(by)
                    .is_some_and(|f| f.uses().any(|u| u.edge().ends().contains(vertex)))
            }
            LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
                faces,
                ..
            })) => faces.contains(&by),
            _ => false,
        };
        match self.kept.iter().find(at_fault) {
            Some(&(face, by)) => DeleteUnsupported::BevelEndStays { face, by }.into(),
            None => error,
        }
    }
}
