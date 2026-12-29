// Written for solidcorex. Apache-2.0.
//! Remove a straight strip with mitred ends. At a four-way corner the
//! stationary planes already fix the tip. Continue the opposite spoke to
//! the wall, then walk the three surviving edges in place of its old rail.
use super::{
    Brep, Curve, Cx, Deleted, Done, EdgeShape, Extent1d, FaceId, Ins, LocalError, Plan, Sense,
    Surface, out_reversed,
};
use scx_brep::{Edge, VertexId};
use scx_num::vector3d::Point3;

fn across(e: Edge<'_>, id: FaceId) -> Option<FaceId> {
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
    e.fins().find(|f| f.face != id).map(|f| f.face)
}
fn line(p: Point3, q: Point3) -> Option<(Curve, Extent1d)> {
    Some((
        scx_curve::Line::through(p, q).ok()?.into(),
        Extent1d::new(0., 1.)?,
    ))
}
fn from(e: Edge<'_>, v: VertexId) -> Option<(Sense, VertexId)> {
    if e.start().id() == v {
        Some((Sense::Forward, e.end().id()))
    } else if e.end().id() == v {
        Some((Sense::Reversed, e.start().id()))
    } else {
        None
    }
}
pub(super) fn plan(
    b: &Brep,
    id: FaceId,
    target: Option<&scx_surface::Plane>,
) -> Option<(FaceId, Plan)> {
    let f = b.face(id)?;
    let Surface::Plane(old) = f.surface() else {
        return None;
    };
    let [lp] = f.record().loops.as_slice() else {
        return None;
    };
    if lp.uses.len() != 4 {
        return None;
    }
    let mut rail = None;
    for u in &lp.uses {
        let e = b.edge(u.edge)?;
        let other = across(e, id)?;
        if !matches!(b.face(other)?.surface(), Surface::Plane(_)) {
            return None;
        }
        if e.ends()
            .iter()
            .all(|&v| b.vertex(v).is_some_and(|p| p.edges().count() == 4))
        {
            if rail.is_some() {
                return None;
            }
            rail = Some((e, other));
        }
    }
    let (hinge, wall) = rail?;
    let face = b.face(wall)?;
    let Surface::Plane(p) = face.surface() else {
        return None;
    };
    let n = p.frame().z().as_vec();
    let tol = b.resolution().zone().mm();
    if n.cross(old.frame().z().as_vec()).length() <= 64. * f64::EPSILON {
        return None;
    }
    if let Some(q) = target
        && (n.cross(q.frame().z().as_vec()).length() > 64. * f64::EPSILON
            || !face.uses().all(|u| {
                (u.edge().start().point() - q.frame().origin())
                    .dot(q.frame().z().as_vec())
                    .abs()
                    <= tol
            }))
    {
        return None;
    }
    let other = |v: VertexId, except: scx_brep::EdgeId| {
        lp.uses
            .iter()
            .filter(|u| u.edge != except)
            .filter_map(|u| b.edge(u.edge))
            .find(|e| e.ends().contains(&v))
    };
    let mut plan = Plan {
        verify_strip: true,
        ..Plan::default()
    };
    plan.touched.insert(wall);
    let mut run = Vec::new();
    let (l, j, sense) = face.record().loops.iter().enumerate().find_map(|(l, r)| {
        r.uses
            .iter()
            .enumerate()
            .find(|(_, u)| u.edge == hinge.id())
            .map(|(j, u)| (l, j, u.sense))
    })?;
    let (mut v, end) = if sense == Sense::Forward {
        (hinge.start().id(), hinge.end().id())
    } else {
        (hinge.end().id(), hinge.start().id())
    };
    let mut last = hinge.id();
    let mut moved = Vec::new();
    for _ in 0..3 {
        let e = other(v, last)?;
        let (s, next) = from(e, v)?;
        let neighbour = across(e, id)?;
        if !plan.touched.insert(neighbour) {
            return None;
        }
        plan.kept.insert(e.id());
        run.push((Ins::Old(e.id()), s));
        if next != end {
            let at = b.vertex(next)?;
            if at.edges().count() != 3 {
                return None;
            }
            let spoke = at
                .edges()
                .find(|r| !lp.uses.iter().any(|u| u.edge == r.id()))?;
            let (_, far) = from(spoke, next)?;
            if !matches!(
                spoke.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) || spoke.fins().len() != 2
            {
                return None;
            }
            let a = b.vertex(far)?.point();
            let d = at.point() - a;
            let t = (p.frame().origin() - at.point()).dot(n) / d.dot(n);
            if !(t.is_finite() && t > 0.) {
                return None;
            }
            let q = at.point() + d * t;
            if !q.is_finite() || (q - at.point()).length() <= tol {
                return None;
            }
            plan.points.insert(next, q);
            moved.push(spoke.id());
        }
        last = e.id();
        v = next;
    }
    if v != end || moved.len() != 2 {
        return None;
    }
    let point = |v| {
        plan.points
            .get(&v)
            .copied()
            .or_else(|| Some(b.vertex(v)?.point()))
    };
    for &e in moved.iter().chain(&plan.kept) {
        let e = b.edge(e)?;
        if !e
            .fins()
            .all(|u| u.face == id || plan.touched.contains(&u.face))
        {
            return None;
        }
        let a = point(e.start().id())?;
        let c = point(e.end().id())?;
        if (a - c).length() <= tol {
            return None;
        }
        plan.spokes.insert(e.id(), line(a, c)?);
    }
    if out_reversed(b, wall).ok()? {
        run.reverse();
        for (_, s) in &mut run {
            *s = s.reversed();
        }
    }
    let edit = plan.edits.entry((wall, l)).or_default();
    edit.out.insert(j);
    edit.new.insert(j, run);
    for &f in &plan.touched {
        plan.apart.insert(f, None);
    }
    Some((wall, plan))
}

pub(crate) fn landing(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Deleted>>, LocalError> {
    let [(id, Surface::Plane(p))] = with else {
        return Ok(None);
    };
    if body.resolution() != cx.doc.resolution() {
        return Ok(None);
    }
    let Some((wall, _)) = plan(body, *id, Some(p)) else {
        return Ok(None);
    };
    let mut done = super::delete_faces(body, &[*id], cx)?;
    let faces = &mut done.changes.faces;
    if !faces.removed.contains(id) || done.body.face(wall).is_none() {
        return Ok(None);
    }
    faces.removed.retain(|f| f != id);
    faces.merged.push(scx_brep::Merge {
        survivor: wall,
        absorbed: vec![*id],
        taken: Vec::new(),
    });
    Ok(Some(done))
}
