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
    rim: EdgeId,
}

fn plan(
    b: &Brep,
    [a, z]: [FaceId; 2],
    request: Request<'_>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Plan> {
    let (lid, bevel) = match (b.face(a)?.surface(), b.face(z)?.surface()) {
        (Surface::Plane(_), Surface::Cone(_)) => (a, z),
        (Surface::Cone(_), Surface::Plane(_)) => (z, a),
        _ => return None,
    };
    tick()?;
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
    let (end, cut) = (target(lid)?, target(bevel)?);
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
    let other = |f: scx_brep::Face<'_>| f.id() != lid && f.id() != bevel;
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
    let mut rim = None;
    for fin in cap.uses() {
        tick()?;
        let e = fin.edge();
        match e.fins().find(|f| f.face != lid)?.face {
            id if id == side.id() => meets = true,
            id if id == bevel && rim.replace(e.id()).is_none() => {}
            _ => return None,
        }
    }
    let closes = d + radius < r - zone;
    let crosses = d + inner > r + zone && d < r - zone && r + d > radius + zone;
    if (meets && !closes) || (!meets && !crosses) {
        return None;
    }
    let behind = c.sense().sign() > 0.;
    Some(Plan {
        lid,
        end,
        bevel,
        cut,
        behind,
        rim: rim?,
    })
}

pub(in crate::direct) fn trim(
    b: &Brep,
    ids: [FaceId; 2],
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    if b.faces().len() != 4 {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let Some(p) = super::scan(cx, &mut budget, |tick| plan(b, ids, request, tick))? else {
        return Ok(None);
    };
    let invalid = || super::super::topology(&ids);
    // Restore the cylinder before moving its end. The section discards
    // the outer part and carries the old bevel as the cutter's origin.
    let healed = stage(
        cx,
        &mut budget,
        |cx| scx_local::delete_faces(b, &[p.bevel], cx).map_err(OffsetError::Local),
        |d| Some(&d.report),
    )?;
    let [face] = healed.changes.faces.kept(p.lid)[..] else {
        return Err(invalid());
    };
    let moved = stage(
        cx,
        &mut budget,
        |cx| {
            scx_local::replace_faces(&healed.body, &[(face, p.end)], cx).map_err(OffsetError::Local)
        },
        |d| Some(&d.report),
    )?;
    let stock = healed.kind::<Moved>().then(moved.kind());
    let Some(mut made) = super::section(stock, p.bevel, &p.cut, p.behind, None, cx, budget)? else {
        return Err(invalid());
    };
    let [cap] = made.changes.faces.kept(p.lid)[..] else {
        return Err(invalid());
    };
    let [cone] = made.changes.faces.kept(p.bevel)[..] else {
        return Err(invalid());
    };
    // Only the intersection of these two supports continues the
    // original rim. The new arc on the cylinder is a different edge.
    for (id, origins) in &mut made.changes.edges.created {
        let edge = made.body.edge(*id).ok_or_else(invalid)?;
        if edge.fins().any(|u| u.face == cap) && edge.fins().any(|u| u.face == cone) {
            *origins = Origins::new(vec![Origin::Edge(p.rim)]);
        }
    }
    Ok(Some(made))
}
