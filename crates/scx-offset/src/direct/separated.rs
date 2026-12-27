// Written for solidcorex. Apache-2.0.
//! Two disjoint strokes, at least one of which needs a new section.
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface, end};
use crate::thin::outward_plane;
use scx_brep::{EdgeShape, FaceSide};
use scx_curve::Curve;
use scx_num::tol::rounding_of_copies;
use scx_num::vector3d::Point3;

// A circular rim on an adjacent wall is entirely below the old
// plane, but straddles the new one. Keeping the old loops would
// cross two edges. The section planner checks the rest of the solid.
fn opens(body: &Brep, id: FaceId, d: f64, tick: &mut dyn FnMut() -> Option<()>) -> Option<bool> {
    let face = body.face(id)?;
    let (p, n) = outward_plane(face)?;
    let zone = body.resolution().zone().mm();
    let mut seen = std::collections::BTreeSet::new();
    for u in face.uses() {
        tick()?;
        let wall = body.face(u.edge().fins().find(|f| f.face != id)?.face)?;
        if !matches!(wall.surface(), Surface::Plane(_)) || !seen.insert(wall.id()) {
            continue;
        }
        for v in wall.uses() {
            tick()?;
            let e = v.edge();
            let EdgeShape::Curve {
                curve: curve @ Curve::Circle(_),
                interval,
            } = e.shape()
            else {
                continue;
            };
            let other = body.face(e.fins().find(|f| f.face != wall.id())?.face)?;
            let Surface::Sphere(s) = other.surface() else {
                continue;
            };
            if other.shell(FaceSide::Front).region().is_solid() != (s.sense().sign() > 0.) {
                continue;
            }
            let (lo, hi) = scx_curve::circle_gap::distance_range(curve, *interval, p, n)?;
            if hi < -zone && hi > d + zone && lo < d - zone {
                return Some(true);
            }
        }
    }
    Some(false)
}

pub(super) fn pair(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let [a, b] = faces else { return Ok(None) };
    if !matches!(
        request,
        Request::Supports(_) | Request::Motion(Motion::Offset(_))
    ) {
        return Ok(None);
    }
    let plane = |id| outward_plane(body.face(id)?);
    let (Some((p, n)), Some((q, m))) = (plane(*a), plane(*b)) else {
        return Ok(None);
    };
    let Some(steps) = super::levels(body, faces, request) else {
        return Ok(None);
    };
    let [(_, left), (_, right)] = steps.as_slice() else {
        return Ok(None);
    };
    let (d, h) = (left.mm(), right.mm());
    let zone = body.resolution().zone().mm();
    let inward = d < -zone && h < -zone;
    let opposed = n.dot(m) < 0. && n.cross(m).length() <= 64. * f64::EPSILON;
    if !(inward || (opposed && d > zone && h > zone)) {
        return Ok(None);
    }
    // The sum of the two clearances is affine, so it is least at
    // a corner of a box that holds the whole body. Positive there, the
    // strokes cannot touch. Test at the closer pair of levels.
    // Each plane given may stand two zones
    // off its level (`parallel_target`: one along it, one by its tilt),
    // and each clearance is read at the planes' and the box's coordinates.
    let separated = body.bounding_box().is_some_and(|bounds| {
        let far = |x: Point3| x.x.abs().max(x.y.abs()).max(x.z.abs());
        bounds.corners().into_iter().all(|x| {
            let size = far(x) + far(p) + far(q) + d.abs() + h.abs();
            let slack = 4. * zone + 2. * rounding_of_copies(size).mm();
            (p - x).dot(n) + d.min(0.) + (q - x).dot(m) + h.min(0.) > slack
        })
    });
    if !separated {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let mut order = [(*a, d), (*b, h)];
    order.sort_by_key(|&(id, _)| id);
    let target = |id| match request {
        Request::Supports(with) => with.iter().find(|(f, _)| *f == id),
        Request::Motion(_) => None,
    };
    let mut first = None;
    for (id, by) in order {
        if (inward && end::scan(cx, &mut budget, |tick| opens(body, id, by, tick))? == Some(true))
            || (opposed
                && end::scan(cx, &mut budget, |tick| {
                    end::clipped_end(body, id, by, target(id).map(|(_, s)| s), tick)
                })? == Some(true))
        {
            first = Some(id);
            break;
        }
    }
    let Some(id) = first else { return Ok(None) };
    let other = if id == *a { *b } else { *a };
    let scan = budget.used();
    let selected = target(id);
    let ask = selected.map_or(request, |at| Request::Supports(std::slice::from_ref(at)));
    let Some(cut) = cx.metered(&mut budget, |cx| {
        end::recess(body, id, ask, selected.map(|(_, s)| s), cx)
    })?
    else {
        return Ok(None);
    };
    // A cut may give several islands, each already in the plane given.
    // Follow the other pick through the section's own history.
    let cut = super::own(cut);
    let kept = cut.changes.faces.kept(other);
    let [next] = kept.as_slice() else {
        return Err(super::topology(faces));
    };
    let single = target(other).map(|(_, s)| (*next, s.clone()));
    let ask = single
        .as_ref()
        .map_or(request, |s| Request::Supports(std::slice::from_ref(s)));
    let rest = cx.metered(&mut budget, |cx| super::bare(&cut.body, &kept, ask, cx))?;
    let mut made = cut.then(rest);
    made.report = made.report.plus_work(scan);
    Ok(Some(made))
}
