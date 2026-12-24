// Written for solidcorex. Apache-2.0.
//! A conical bevel can end on a cylinder or grow back into a full ring.
use super::super::{Request, stage};
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Surface};
use scx_brep::{EdgeId, FaceSide, Origin, Origins};
use scx_num::math::Affine;

struct Plan {
    lid: FaceId,
    end: Surface,
    bevel: FaceId,
    cut: Surface,
    behind: bool,
    second: Option<FaceId>,
    rims: Vec<EdgeId>,
}

fn plan(
    b: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Plan> {
    // On oblique stock the plane circle can cross the wall four
    // times, leaving two separate pieces of the same bevel.
    let mut bands = Vec::new();
    let mut lid = None;
    for &id in ids {
        tick()?;
        match b.face(id)?.surface() {
            Surface::Plane(_) if lid.replace(id).is_none() => {}
            Surface::Cone(_) => bands.push(id),
            _ => return None,
        }
    }
    if bands.len() + 3 != b.faces().len() {
        return None;
    }
    bands.sort_unstable();
    let bevel = *bands.first()?;
    let second = bands.get(1).copied();
    // A lateral drag leaves the supporting plane invariant. It
    // need not be listed among the changed faces.
    for &id in &bands {
        for fin in b.face(id)?.uses() {
            tick()?;
            for other in fin.edge().fins() {
                if matches!(b.face(other.face)?.surface(), Surface::Plane(_)) {
                    if lid.is_some_and(|old| old != other.face) {
                        return None;
                    }
                    lid = Some(other.face);
                }
            }
        }
    }
    let lid = lid?;
    let target = |id| match request {
        Request::Motion(Motion::Translate(v)) if v.is_finite() => Some(
            b.face(id)?
                .surface()
                .transformed(&Affine::translation(v))
                .ok()?
                .0,
        ),
        Request::Supports(with) => Some(with.iter().find(|(f, _)| *f == id)?.1.clone()),
        Request::Motion(_) => None,
    };
    let cap = b.face(lid)?;
    let band = b.face(bevel)?;
    let Surface::Cone(before) = band.surface() else {
        return None;
    };
    let end = if ids.contains(&lid) {
        target(lid)?
    } else {
        cap.surface().clone()
    };
    let cut = target(bevel)?;
    if let Some(other) = second {
        let face = b.face(other)?;
        if face.surface() != band.surface()
            || face.shell(FaceSide::Front).region().is_solid()
                != band.shell(FaceSide::Front).region().is_solid()
            || target(other)? != cut
        {
            return None;
        }
    }
    let (Surface::Plane(old), Surface::Plane(p), Surface::Cone(c)) = (cap.surface(), &end, &cut)
    else {
        return None;
    };
    let (_, n) = crate::thin::outward_plane(cap)?;
    let eps = 64. * f64::EPSILON;
    let axis = c.frame().z().as_vec() * c.sense().sign();
    // Only an exterior taper, never the flared mouth of a bore.
    let old_axis = before.frame().z().as_vec() * before.sense().sign();
    if band.shell(FaceSide::Front).region().is_solid() == (before.sense().sign() > 0.)
        || old_axis.cross(n).length() > eps
        || old_axis.dot(n) * before.slope() >= 0.
        || p.frame().z().as_vec().dot(old.frame().z().as_vec()) <= 0.
        || p.frame().z().as_vec().cross(n).length() > eps
        || axis.cross(n).length() > eps
        || axis.dot(n) * c.slope() >= 0.
    {
        return None;
    }
    let other = |f: scx_brep::Face<'_>| f.id() != lid && !bands.contains(&f.id());
    let side = b
        .faces()
        .find(|f| other(*f) && matches!(f.surface(), Surface::Cylinder(_)))?;
    let Surface::Cylinder(w) = side.surface() else {
        return None;
    };
    let base = b.faces().find(|f| other(*f) && f.id() != side.id())?;
    let (q, m) = crate::thin::outward_plane(base)?;
    let u = w.frame().z().as_vec();
    let zone = b.resolution().zone().mm();
    let r = w.radius().mm();
    // The fixed end is a disk in its own plane (an ellipse on oblique
    // stock). Bound it by the projected radius about its axis point.
    if side.shell(FaceSide::Front).region().is_solid() == (w.sense().sign() > 0.)
        || n.dot(u) * m.dot(u) >= 0.
        || b.lumps().take(2).count() != 1
    {
        return None;
    }
    // A cut through the opposite disk would be a different event.
    for fin in base.uses() {
        tick()?;
        if fin.edge().fins().find(|f| f.face != base.id())?.face != side.id() {
            return None;
        }
    }
    let center = w.frame().origin() + u * ((q - w.frame().origin()).dot(m) / u.dot(m));
    let reach = r / u.dot(m).abs();
    let h = (p.frame().origin() - c.frame().origin()).dot(axis);
    let tip = c.frame().origin() + axis * h;
    let radius = c.radius().mm() + c.slope() * h;
    let depth = (tip - center).dot(n);
    let rise = depth - reach * m.cross(n).length();
    if !(radius > zone
        && rise > zone
        && (tip - center).cross(n).length() + reach + zone < radius + rise * c.slope().abs())
    {
        return None;
    }

    // Project the rim disk onto a normal section of the cylinder.
    // Its ellipse contains a disk of radius r*cos and lies inside
    // one of radius r. Require a strict change of incidence.
    let d = (tip - w.frame().origin()).cross(u).length();
    let inner = radius * n.dot(u).abs();
    let mut meets = false;
    let mut rims = Vec::new();
    for fin in cap.uses() {
        tick()?;
        let e = fin.edge();
        match e.fins().find(|f| f.face != lid)?.face {
            id if id == side.id() => meets = true,
            id if bands.contains(&id) => rims.push((id, e.id())),
            _ => return None,
        }
    }
    // At exact tangency the cap and cylinder have a vertex in common,
    // with no arc between them. Read it from incidence, including seams.
    rims.sort_unstable();
    if !rims.iter().map(|x| x.0).eq(bands) {
        return None;
    }
    let rim = rims.first()?.1;
    let mut touches = false;
    if !meets {
        for edge in b.edge(rim)?.start().edges() {
            tick()?;
            if edge.fins().any(|f| f.face == side.id()) {
                touches = true;
                break;
            }
        }
    }
    let closes = d + radius < r - zone;
    let crosses = d + inner > r + zone && d < r - zone && r + d > radius + zone;
    // The section, not this bound, decides the contact. For axial
    // stock the projected rim is a circle even at first touch.
    let tangent = n.cross(u).length() <= eps && d > zone && (d + radius - r).abs() <= zone;
    if !((meets || touches) && closes || !meets && crosses || !touches && tangent) {
        return None;
    }
    let behind = c.sense().sign() > 0.;
    Some(Plan {
        lid,
        end,
        bevel,
        cut,
        behind,
        second,
        rims: rims.into_iter().map(|x| x.1).collect(),
    })
}

pub(in crate::direct) fn trim(
    b: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    let Some(p) = super::scan(cx, &mut budget, |tick| plan(b, ids, request, tick))? else {
        return Ok(None);
    };
    let invalid = || super::super::topology(ids);
    // Restore the cylinder before moving its end. The section discards
    // the outer part and carries the old bevel as the cutter's origin.
    let healed = stage(
        cx,
        &mut budget,
        |cx| scx_local::delete_faces(b, &[p.bevel], cx).map_err(OffsetError::Local),
        |d| Some(&d.report),
    )?;
    // The two patches are disconnected. Close their separate
    // boundaries in order, following the surviving face.
    let healed = if let Some(id) = p.second {
        let [next] = healed.changes.faces.kept(id)[..] else {
            return Err(invalid());
        };
        let rest = stage(
            cx,
            &mut budget,
            |cx| scx_local::delete_faces(&healed.body, &[next], cx).map_err(OffsetError::Local),
            |d| Some(&d.report),
        )?;
        healed.then(rest)
    } else {
        healed
    };
    let [face] = healed.changes.faces.kept(p.lid)[..] else {
        return Err(invalid());
    };
    let stock = if ids.contains(&p.lid) {
        let moved = stage(
            cx,
            &mut budget,
            |cx| {
                scx_local::replace_faces(&healed.body, &[(face, p.end)], cx)
                    .map_err(OffsetError::Local)
            },
            |d| Some(&d.report),
        )?;
        healed.kind::<Moved>().then(moved.kind())
    } else {
        healed.kind::<Moved>()
    };
    let Some(mut made) = super::section(stock, p.bevel, &p.cut, p.behind, None, cx, budget)? else {
        return Err(invalid());
    };
    let [cap] = made.changes.faces.kept(p.lid)[..] else {
        return Err(invalid());
    };
    let cones = made.changes.faces.kept(p.bevel);
    if cones.is_empty() {
        return Err(invalid());
    }
    if let Some(other) = p.second {
        for (id, origins) in &mut made.changes.faces.created {
            if cones.contains(id) {
                *origins = Origins::new(vec![Origin::Face(p.bevel), Origin::Face(other)]);
            }
        }
    }
    // Only the intersection of these two supports continues the
    // original rim. The new arc on the cylinder is a different edge.
    for (id, origins) in &mut made.changes.edges.created {
        let edge = made.body.edge(*id).ok_or_else(invalid)?;
        if edge.fins().any(|u| u.face == cap) && edge.fins().any(|u| cones.contains(&u.face)) {
            *origins = Origins::new(p.rims.iter().copied().map(Origin::Edge).collect());
        }
    }
    Ok(Some(made))
}
