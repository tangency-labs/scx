// Written for solidcorex. Apache-2.0.
//! A cap can travel off the narrow end of a conical land and onto
//! the cylinder behind it. At the shared parallel the cone has no
//! area left. Remove it before asking for a topology-preserving move.
use super::{Brep, Cx, Done, FaceId, Moved, OffsetError, Request, Surface};
use scx_brep::{EdgeId, EdgeShape, Face};
use scx_num::vector3d::{Point3, Vec3};
use std::collections::BTreeSet;

const EPS: f64 = 64. * f64::EPSILON;

// Read a complete band. A seam has two uses on this face. A real
// lateral trim, a hole or a split parallel rules out this construction.
fn other_end(
    face: Face<'_>,
    from: EdgeId,
    n: Vec3,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<(EdgeId, FaceId, Point3)> {
    let mut end = None;
    for u in face.uses() {
        tick()?;
        let edge = u.edge();
        let mut fins = edge.fins();
        let (a, b) = (fins.next()?.face, fins.next()?.face);
        if fins.next().is_some() {
            return None;
        }
        if a == b {
            continue;
        }
        let EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(c),
            ..
        } = edge.shape()
        else {
            return None;
        };
        if edge.start().id() != edge.end().id() || c.frame().z().as_vec().cross(n).length() > EPS {
            return None;
        }
        if edge.id() != from {
            if end.is_some() {
                return None;
            }
            let next = if a == face.id() { b } else { a };
            end = Some((edge.id(), next, c.frame().origin()));
        }
    }
    end
}

fn passed(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<BTreeSet<FaceId>> {
    let mut gone = BTreeSet::new();
    for (i, &id) in faces.iter().enumerate() {
        tick()?;
        let cap = body.face(id)?;
        let (p, n) = crate::thin::outward_plane(cap)?;
        let depth = -super::vanish::distance(request, i, p, n)?;
        if !depth.is_finite() || depth <= 0. {
            continue;
        }
        for u in cap.uses() {
            tick()?;
            let edge = u.edge();
            if edge.start().id() != edge.end().id() {
                continue;
            }
            let other = edge.fins().take(2).find(|f| f.face != id)?.face;
            let land = body.face(other)?;
            let Surface::Cone(cone) = land.surface() else {
                continue;
            };
            if cone.frame().z().as_vec().cross(n).length() > EPS {
                return None;
            }
            let (rim, wall, q) = other_end(land, edge.id(), n, tick)?;
            let wall = body.face(wall)?;
            let Surface::Cylinder(c) = wall.surface() else {
                return None;
            };
            if c.frame().z().as_vec().cross(n).length() > EPS {
                return None;
            }
            let reach = (p - q).dot(n);
            let zone = body.resolution().zone().mm();
            // Subtracting transformed origins can lose one representable
            // step in the travel direction. Never use a modelling zone
            // of travel, or absorb a resolvable radial change on a steep cone.
            let step = |t: f64| t.abs().next_up() - t.abs();
            let space = step(q.x) * n.x.abs() + step(q.y) * n.y.abs() + step(q.z) * n.z.abs();
            let noise = (EPS * c.radius().mm()).max(space).min(zone * 1e-4);
            if !reach.is_finite()
                || reach <= zone
                || (reach - depth) * cone.slope().abs().max(1.) > noise
            {
                continue;
            }
            if let Request::Supports(with) = request {
                let (key, target) = with.get(i)?;
                if *key != id || !super::parallel_target(body, cap.surface(), target, -n * depth) {
                    return None;
                }
            }
            let (_, _, stop) = other_end(wall, rim, n, tick)?;
            if (p - stop).dot(n) <= depth + zone {
                return None;
            }
            gone.insert(other);
        }
    }
    (!gone.is_empty()).then_some(gone)
}

pub(super) fn heal(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    // Every qualifying parallel is a whole loop on its cap. A single
    // polygonal loop rules this out without scanning any of its edges.
    if let [id] = faces
        && let Some(cap) = body.face(*id)
        && cap.loops().len() == 1
        && cap.loops().next().is_some_and(|ring| ring.len() != 1)
    {
        return Ok(None);
    }
    let Some(gone) = super::end::scan(cx, budget, |tick| passed(body, faces, request, tick))?
    else {
        return Ok(None);
    };
    let ids: Vec<_> = gone.into_iter().collect();
    let healed = super::stage(
        cx,
        budget,
        |cx| {
            scx_local::delete_faces(body, &ids, cx).map_err(|e| match e {
                scx_local::LocalError::Stopped => OffsetError::Stopped,
                other => OffsetError::Local(other),
            })
        },
        |d| Some(&d.report),
    )?;
    // A private repair must leave the actual selected supports intact.
    for &id in faces {
        if healed.changes.faces.kept(id) != [id]
            || healed.body.face(id).map(Face::surface) != body.face(id).map(Face::surface)
        {
            return Err(super::topology(faces));
        }
    }
    cx.metered(budget, |cx| crate::join::gate(&healed.body, cx))?;
    Ok(Some(healed.kind()))
}
