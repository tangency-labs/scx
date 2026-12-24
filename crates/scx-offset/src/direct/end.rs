// Written for solidcorex. Apache-2.0.
//! A section across the rulings of a straight extrusion. Extend its
//! selected end beyond the entire requested section before cutting.
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Surface};
use crate::OffsetDefect;
use scx_brep::{FaceSide, Origin, Origins, PartError, op::Report};
use std::collections::BTreeSet;

mod flat;

fn plan(
    b: &Brep,
    id: FaceId,
    target: &Surface,
    other: Option<&(FaceId, Surface)>,
) -> Option<(scx_num::vector3d::Vec3, bool)> {
    let f = b.face(id)?;
    let (Surface::Plane(old), Surface::Plane(new)) = (f.surface(), target) else {
        return None;
    };
    let side = match (
        f.shell(FaceSide::Front).region().is_solid(),
        f.shell(FaceSide::Back).region().is_solid(),
    ) {
        (false, true) => 1.,
        (true, false) => -1.,
        _ => return None,
    };
    let n = old.frame().z().as_vec() * side;
    let m = new.frame().z().as_vec() * side;
    if b.lumps().count() != 1 {
        return None;
    }
    let adjacent = |g: scx_brep::Face<'_>| {
        g.uses()
            .flat_map(|u| u.edge().fins())
            .filter(|u| u.face != g.id())
            .map(|u| u.face)
            .collect::<BTreeSet<_>>()
    };
    let walls = adjacent(f);
    // The moving lid may have been tilted in an earlier edit. Read
    // the extrusion direction from the fixed end and certify every
    // ruling. No intermediate shelf or other shell may be swallowed.
    let base = b
        .faces()
        .find(|g| g.id() != id && !walls.contains(&g.id()))?;
    if adjacent(base) != walls || walls.len() + 2 != b.faces().len() {
        return None;
    }
    let Surface::Plane(bottom) = base.surface() else {
        return None;
    };
    let dir = bottom.frame().z().as_vec()
        * if base.shell(FaceSide::Front).region().is_solid() {
            1.
        } else {
            -1.
        };
    let lower = if let Some((other_id, Surface::Plane(lower))) = other {
        if *other_id != base.id()
            || n.cross(dir).length() > 64. * f64::EPSILON
            || lower.frame().z().as_vec().dot(bottom.frame().z().as_vec()) <= f64::EPSILON.sqrt()
        {
            return None;
        }
        lower
    } else {
        bottom
    };
    let axis = lower.frame().z().as_vec();
    let (before, cos) = (n.dot(dir), m.dot(dir));
    if before <= f64::EPSILON.sqrt() || cos <= f64::EPSILON.sqrt() {
        return None;
    }
    let eps = 64. * f64::EPSILON;
    for id in walls {
        match b.face(id)?.surface() {
            Surface::Plane(p) if p.frame().z().as_vec().dot(dir).abs() <= eps => {}
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(dir).length() <= eps => {}
            _ => return None,
        }
    }
    let p = old.frame().origin();
    let mut h = 0_f64;
    // Projection to the old plane followed by the signed distance
    // along a ruling is affine. Its maximum over the box is at a corner.
    let mut lift = 0_f64;
    let mut minimum = f64::INFINITY;
    for x in b.bounding_box()?.corners() {
        let y = x - dir * ((x - p).dot(n) / before);
        let height = (x - bottom.frame().origin()).dot(dir);
        h = h.max(height);
        let low = (lower.frame().origin() - x).dot(axis) / axis.dot(dir);
        minimum = minimum.min((new.frame().origin() - x).dot(m) / cos - low);
        lift = lift.max((lower.frame().origin() - y).dot(axis) / axis.dot(dir));
        lift = lift.max((new.frame().origin() - y).dot(m) / cos);
    }
    // The target height above the fixed end is affine along the
    // projected stock box. Ordinary edits clear of the base stay local.
    if minimum > b.resolution().zone().mm() || m.cross(axis).length() <= eps {
        return None;
    }
    let step = lift + h;
    if !step.is_finite() || step * eps > b.resolution().zone().mm() {
        return None;
    }
    Some((dir * step, side > 0.))
}

pub(super) fn trim(
    b: &Brep,
    id: FaceId,
    target: &Surface,
    other: Option<&(FaceId, Surface)>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some((lift, behind)) = plan(b, id, target, other) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    if other.is_none() {
        let before = budget.used();
        let clipped = scx_local::clip_end(b, id, target, cx, &mut budget);
        cx.scratch.note_charged(budget.used() - before);
        if let Some(done) = clipped.map_err(OffsetError::Local)? {
            cx.metered(&mut budget, |cx| crate::join::gate(&done.body, cx))?;
            return Ok(Some(done));
        }
    }
    let raised = super::stage(
        cx,
        &mut budget,
        |cx| {
            if let Some(other) = other {
                let raised = b
                    .face(id)
                    .ok_or_else(|| super::topology(&[id]))?
                    .surface()
                    .transformed(&scx_num::math::Affine::translation(lift))
                    .map_err(|_| super::topology(&[id]))?
                    .0;
                scx_local::replace_faces(b, &[(id, raised), other.clone()], cx)
                    .map(Done::kind)
                    .map_err(OffsetError::Local)
            } else {
                scx_local::move_faces(b, &[id], Motion::Translate(lift), cx)
                    .map_err(OffsetError::Local)
            }
        },
        |d| Some(&d.report),
    )?;
    section(raised, id, target, behind, None, cx, budget)
}

fn section(
    raised: Done<Moved>,
    id: FaceId,
    target: &Surface,
    behind: bool,
    request: Option<super::Request<'_>>,
    cx: &mut Cx<'_>,
    mut budget: scx_brep::op::StepBudget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let made = partition(raised, id, target, behind, cx, &mut budget)?;
    finish_section(made, id, request, cx, budget)
}

fn partition(
    raised: Done<Moved>,
    id: FaceId,
    target: &Surface,
    behind: bool,
    cx: &mut Cx<'_>,
    budget: &mut scx_brep::op::StepBudget,
) -> Result<Done<Moved>, OffsetError> {
    let cut = super::stage(
        cx,
        budget,
        |cx| {
            scx_boolean::split(&raised.body, &scx_boolean::Tool::Surface(target), cx)
                .map_err(OffsetError::Boolean)
        },
        |s| Some(&s.done.report),
    )?;
    let keep = if behind { &cut.back } else { &cut.front };
    if keep.is_empty() {
        return Err(OffsetError::NoSolid);
    }
    let (part, changes) = cut.done.body.part(keep, cx.doc).map_err(|e| match e {
        PartError::TableFull(t) => OffsetError::Defect(OffsetDefect::Table(t)),
        PartError::Unfinished(u) => OffsetError::Defect(OffsetDefect::Finish(u.cause)),
        _ => OffsetError::NoSolid,
    })?;
    let mut made = raised
        .then(cut.done.kind())
        .then(Done::new(part, changes, Report::empty(0)));
    // A cut creates its own surface. It replaces the original support
    // even when one top loop separates into several islands.
    let mut found = false;
    let bounds = made.body.bounding_box().ok_or(OffsetError::NoSolid)?;
    for (g, src) in &mut made.changes.faces.created {
        if src
            .as_slice()
            .iter()
            .any(|o| matches!(o, Origin::Operand(..)))
            && made.body.face(*g).is_some_and(|x| {
                scx_surface::same_surface(x.surface(), target, &bounds, cx.doc.resolution())
            })
        {
            *src = Origins::new(vec![Origin::Face(id)]);
            found = true;
        }
    }
    if !found || made.body.face(id).is_some() {
        return Err(super::topology(&[id]));
    }
    Ok(made)
}

fn finish_section(
    mut made: Done<Moved>,
    id: FaceId,
    request: Option<super::Request<'_>>,
    cx: &mut Cx<'_>,
    mut budget: scx_brep::op::StepBudget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    // The cutter supplies its own plane frame. Reapply an explicit
    // replacement to every retained cap before checking the result.
    if let Some(request) = request {
        made = super::support_chart(made, id, request, cx)?;
    }
    cx.metered(&mut budget, |cx| crate::join::gate(&made.body, cx))?;
    made.report = Report {
        work: budget.used(),
        ..made.report
    };
    Ok(Some(made))
}

/// Both recess planners can inspect remote stock. A geometric miss
/// returns None, but cancellation and exhaustion must end the edit.
pub(super) fn scan<T>(
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
    plan: impl FnOnce(&mut dyn FnMut() -> Option<()>) -> Option<T>,
) -> Result<Option<T>, OffsetError> {
    let mut status = Ok(());
    let out = plan(&mut || {
        status = cx
            .stop
            .check()
            .map_err(|_| OffsetError::Stopped)
            .and_then(|()| {
                cx.scratch.note_charged(1);
                budget.charge(1).map_err(|_| OffsetError::Exhausted)
            });
        status.as_ref().ok().copied()
    });
    status?;
    Ok(out)
}

// A cap and a side flat can cross their common chord in a single
// edit. Keep the target planes together, including their chart frames.
// Do not infer a flat from which of the two faces was picked first.
pub(super) fn paired(
    b: &Brep,
    ids: [FaceId; 2],
    request: super::Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let read = |i: usize, id| {
        let f = b.face(id)?;
        let (p, n) = crate::thin::outward_plane(f)?;
        let target = match request {
            super::Request::Supports(with) => {
                let (_, plane @ Surface::Plane(_)) = with.get(i)? else {
                    return None;
                };
                plane.clone()
            }
            super::Request::Motion(by) => {
                let v = match by {
                    Motion::Offset(d) => n * d.mm(),
                    Motion::Translate(v) => v,
                    _ => return None,
                };
                f.surface()
                    .transformed(&scx_num::math::Affine::translation(v))
                    .ok()?
                    .0
            }
        };
        let Surface::Plane(t) = &target else {
            return None;
        };
        let d = flat::travel(t.frame().origin(), p, n);
        if !d.is_finite()
            || d.abs() <= b.resolution().zone().mm()
            || t.frame().z().as_vec().cross(n).length() > 64. * f64::EPSILON
            || !super::parallel_target(b, f.surface(), &target, n * d)
        {
            return None;
        }
        Some(((id, target), n, d))
    };
    let [a, z] = ids;
    let (Some(left), Some(right)) = (read(0, a), read(1, z)) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    let (left, right) = if a < z { (left, right) } else { (right, left) };
    if left.1.cross(right.1).length() <= 64. * f64::EPSILON {
        return Ok(None);
    }
    // At most one choice of end has its normal along the cylinder.
    // A failed construction is final. Only a declined plan can pass.
    for ((side, _, d), (end, _, _)) in [(&left, &right), (&right, &left)] {
        if *d <= 0. {
            continue;
        }
        let single = super::Request::Supports(std::slice::from_ref(side));
        if let Some(done) = cx.metered(&mut budget, |cx| {
            with_cap(b, side.0, single, Some(&side.1), Some(end), cx)
        })? {
            return Ok(Some(done));
        }
    }
    Ok(None)
}

/// An inward plane can run into a new rim on a neighbouring wall.
/// Extending only the old rails would then leave a self-crossing
/// loop. Split only if the moving face supports the whole cap and
/// unrelated features stay clear of its sweep.
pub(super) fn recess(
    b: &Brep,
    id: FaceId,
    request: super::Request<'_>,
    moved: Option<&Surface>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    with_cap(b, id, request, moved, None, cx)
}

fn with_cap(
    b: &Brep,
    id: FaceId,
    request: super::Request<'_>,
    moved: Option<&Surface>,
    cap: Option<&(FaceId, Surface)>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some(face) = b.face(id) else {
        return Ok(None);
    };
    let Some((p, n)) = crate::thin::outward_plane(face) else {
        return Ok(None);
    };
    let d = match (request, moved) {
        (super::Request::Motion(Motion::Offset(d)), _) => d.mm(),
        (_, Some(Surface::Plane(t)))
            if t.frame().z().as_vec().cross(n).length() <= 64. * f64::EPSILON =>
        {
            flat::travel(t.frame().origin(), p, n)
        }
        _ => return Ok(None),
    };
    if !d.is_finite() || (d == 0. && cap.is_none()) {
        return Ok(None);
    }
    // Both the clearance test and the section must use the same
    // plane. A tiny tilt about a distant origin can change the cut.
    if let Some(target) = moved
        && !super::parallel_target(b, face.surface(), target, n * d)
    {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let moving = match cap {
        Some((end, Surface::Plane(q))) => Some((*end, q.frame().origin())),
        Some(_) => return Ok(None),
        None => None,
    };
    let destination = match moved {
        Some(Surface::Plane(t)) => t.frame().origin(),
        _ => p + n * d,
    };
    let event = scan(cx, &mut budget, |tick| {
        flat::event(b, id, p, n, (d, destination, false), moving, tick)
    })?;
    if cap.is_some()
        && !matches!(
            event,
            Some(flat::Event::Shorten | flat::Event::Advance(_) | flat::Event::Gone)
        )
    {
        return Ok(None);
    }
    // Extending the trimmed net first can leave an extra spline span
    // on each side. Carry the proved circular supports through the
    // entire outward stroke, including a stop just before contact.
    let (event, recovered) = if matches!(event, Some(flat::Event::Net)) {
        let mut found = (None, None);
        if let Some((stock, changes)) = flat::net::stock(b, id, cx, &mut budget)? {
            let contact = scan(cx, &mut budget, |tick| {
                flat::event(&stock, id, p, n, (d, destination, true), None, tick)
            })?;
            if matches!(
                contact,
                Some(flat::Event::Gone | flat::Event::Shorten | flat::Event::Advance(_))
            ) {
                found = (
                    contact,
                    Some(Done::<Moved>::new(stock, changes, Report::empty(0))),
                );
            }
        }
        found
    } else {
        (event, None)
    };
    if let Some(flat::Event::Ring(draft)) = event {
        let (body, changes) = draft.finish(cx.doc).map_err(|_| super::topology(&[id]))?;
        cx.metered(&mut budget, |cx| crate::join::gate(&body, cx))?;
        return Ok(Some(Done::new(body, changes, Report::empty(budget.used()))));
    }
    if let Some(flat::Event::PastFlat(side)) = event {
        let target = if let Some(s) = moved {
            s.clone()
        } else {
            face.surface()
                .transformed(&scx_num::math::Affine::translation(n * d))
                .map_err(|_| super::topology(&[id]))?
                .0
        };
        let plane = b
            .face(side)
            .ok_or_else(|| super::topology(&[id]))?
            .surface();
        let fixed = [(side, plane.clone())];
        return cx.metered(&mut budget, |cx| {
            with_cap(
                b,
                side,
                super::Request::Supports(&fixed),
                Some(plane),
                Some(&(id, target)),
                cx,
            )
        });
    }
    // Even a sub-zone final stroke can reach the last support.
    // Only a proved disappearance can bypass the small-move guard.
    if cap.is_none()
        && d.abs() <= b.resolution().zone().mm()
        && !(d > 0. && matches!(event, Some(flat::Event::Gone)))
    {
        return Ok(None);
    }
    if event.is_none() {
        if d > 0. {
            let result = cx.metered(&mut budget, |cx| {
                super::return_bevel::restore(b, id, p, n, d, request, cx)
            })?;
            return Ok(result.map(|mut made| {
                made.report = Report {
                    work: budget.used(),
                    ..made.report
                };
                made
            }));
        }
        if scan(cx, &mut budget, |tick| crosses(b, face, p, n, d, tick))?.is_none() {
            return Ok(None);
        }
    }
    let translated;
    let target = if let super::Request::Supports([(_, target)]) = request {
        target
    } else {
        let delta = if matches!(event, Some(flat::Event::Advance(_)))
            && matches!(request, super::Request::Motion(Motion::Offset(_)))
        {
            flat::displacement(p, n, d, b.resolution().zone().mm())
        } else {
            n * d
        };
        translated = face
            .surface()
            .transformed(&scx_num::math::Affine::translation(delta))
            .map_err(|_| super::topology(&[id]))?
            .0;
        &translated
    };
    let Surface::Plane(plane) = target else {
        return Ok(None);
    };
    let behind = plane.frame().z().as_vec().dot(n) > 0.;
    let lift = match event {
        Some(flat::Event::Lift(end)) => Some(end),
        _ => None,
    };
    let remove = lift.unwrap_or(id);
    let mut stock = if lift.is_some()
        || matches!(
            event,
            Some(flat::Event::Shorten | flat::Event::Advance(_) | flat::Event::Gone)
        ) {
        // Rejoin the wall before cutting. The original plane would
        // truncate the new section on the outward stroke.
        let mut healed = super::stage(
            cx,
            &mut budget,
            |cx| {
                scx_local::delete_faces(
                    recovered.as_ref().map_or(b, |done| &done.body),
                    &[remove],
                    cx,
                )
                .map(Done::kind)
                .map_err(|e| match e {
                    scx_local::LocalError::Stopped => OffsetError::Stopped,
                    other => OffsetError::Local(other),
                })
            },
            |v| Some(&v.report),
        )?;
        if let Some(before) = recovered {
            healed = before.then(healed);
        }
        if let Some((end, target)) = cap {
            let kept = healed.changes.faces.kept(*end);
            let [e] = kept.as_slice() else {
                return Err(super::topology(&[id, *end]));
            };
            let shifted = super::stage(
                cx,
                &mut budget,
                |cx| {
                    scx_local::replace_faces(&healed.body, &[(*e, target.clone())], cx)
                        .map(Done::kind)
                        .map_err(|e| match e {
                            scx_local::LocalError::Stopped => OffsetError::Stopped,
                            other => OffsetError::Local(other),
                        })
                },
                |done| Some(&done.report),
            )?;
            healed = healed.then(shifted);
        }
        if matches!(event, Some(flat::Event::Gone)) {
            cx.metered(&mut budget, |cx| crate::join::gate(&healed.body, cx))?;
            healed.report = Report {
                work: budget.used(),
                ..healed.report
            };
            return Ok(Some(healed));
        }
        healed
    } else {
        Done::new(
            b.clone(),
            scx_brep::Changes::default(),
            Report::empty(budget.used()),
        )
    };
    let advance = if let Some(flat::Event::Advance(by)) = event {
        let (inside, _) = target
            .transformed(&scx_num::math::Affine::translation(by))
            .map_err(|_| super::topology(&[id]))?;
        stock = partition(stock, id, &inside, behind, cx, &mut budget)?;
        true
    } else {
        false
    };
    // Both cases have the final neighbours of the selected flat.
    // A lifted support still has to be put back after the move.
    if advance || remove != id {
        let kept = stock.changes.faces.kept(id);
        let [picked] = kept.as_slice() else {
            return Err(super::topology(&[id]));
        };
        let moved = super::stage(
            cx,
            &mut budget,
            |cx| {
                scx_local::replace_faces(&stock.body, &[(*picked, target.clone())], cx)
                    .map(Done::kind)
                    .map_err(|e| match e {
                        scx_local::LocalError::Stopped => OffsetError::Stopped,
                        other => OffsetError::Local(other),
                    })
            },
            |v| Some(&v.report),
        )?;
        if advance {
            return finish_section(stock.then(moved), id, Some(request), cx, budget);
        }
        let cap = b.face(remove).ok_or_else(|| super::topology(&[id]))?;
        return section(
            stock.then(moved),
            remove,
            cap.surface(),
            cap.shell(FaceSide::Back).region().is_solid(),
            None,
            cx,
            budget,
        );
    }
    section(stock, id, target, behind, Some(request), cx, budget)
}

fn crosses(
    b: &Brep,
    face: scx_brep::Face<'_>,
    p: scx_num::vector3d::Point3,
    n: scx_num::vector3d::Vec3,
    d: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<()> {
    let zone = b.resolution().zone().mm();
    let mut pockets = BTreeSet::new();
    let mut walls = BTreeSet::new();
    for u in face.uses() {
        tick()?;
        let w = u.edge().fins().find(|f| f.face != face.id())?.face;
        let g = b.face(w)?;
        if let Surface::Sphere(s) = g.surface() {
            if g.shell(FaceSide::Front).region().is_solid() != (s.sense().sign() > 0.) {
                return None;
            }
            pockets.insert(w);
            continue;
        }
        // A split of the picked plane is a separate patch. A
        // section through both would move an unselected face.
        let (_, wall) = crate::thin::outward_plane(b.face(w)?)?;
        if wall.cross(n).length() <= 64. * f64::EPSILON {
            return None;
        }
        walls.insert(w);
    }

    for &w in &walls {
        tick()?;
        for u in b.face(w)?.uses() {
            tick()?;
            let scx_brep::EdgeShape::Curve {
                curve: curve @ (scx_curve::Curve::Circle(_) | scx_curve::Curve::Ellipse(_)),
                interval,
            } = u.edge().shape()
            else {
                continue;
            };
            let (lo, hi) = scx_curve::circle_gap::distance_range(curve, *interval, p, n)?;
            if lo >= d - zone || hi <= d + zone {
                continue;
            }
            let f = b.face(u.edge().fins().find(|f| f.face != w)?.face)?;
            let sign = match f.surface() {
                Surface::Sphere(s) => s.sense().sign(),
                Surface::Cylinder(s) => s.sense().sign(),
                _ => return None,
            };
            if f.shell(FaceSide::Front).region().is_solid() != (sign > 0.) {
                return None;
            }
            pockets.insert(f.id());
        }
    }
    if pockets.is_empty() || b.lumps().take(2).count() != 1 {
        return None;
    }
    // Linear height on a plane peaks on its boundary. The interior
    // of an inward-facing round wall cannot support the solid.
    for f in b.faces() {
        tick()?;
        if pockets.contains(&f.id()) {
            // A seam belongs to the recess itself. Every other
            // boundary must also be checked from a planar neighbour.
            for fin in f.uses().flat_map(|u| u.edge().fins()) {
                tick()?;
                if fin.face != f.id() && pockets.contains(&fin.face) {
                    return None;
                }
            }
            continue;
        }
        let local = f.id() == face.id() || walls.contains(&f.id());
        if !local
            && f.bounding_box()
                .is_some_and(|bx| bx.span_along(p, n)[1] < d - zone)
        {
            continue;
        }
        if !matches!(f.surface(), Surface::Plane(_)) {
            return None;
        }
        for u in f.uses() {
            tick()?;
            let scx_brep::EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                return None;
            };
            let (_, hi) = scx_curve::circle_gap::distance_range(curve, *interval, p, n)?;
            if hi > zone || (!local && hi >= d - zone) {
                return None;
            }
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{
        frame::Frame,
        units::Length,
        vector3d::{Point3, Vec3},
    };

    #[test]
    fn an_inward_section_must_match_the_clearance_plane() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let b = scx_make::block(&Frame::WORLD, [Length::from_mm(10.); 3], cx)
            .unwrap()
            .body;
        let centre = Point3::new(5., 5., 10.);
        let frame = Frame::new(centre, Vec3::Z, Vec3::X).unwrap();
        let tool = scx_make::sphere(&frame, Length::from_mm(2.), cx)
            .unwrap()
            .body;
        let body = scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let id = body
            .faces()
            .find(|f| crate::thin::outward_plane(*f).is_some_and(|(_, n)| n.z > 0.99))
            .unwrap()
            .id();
        // The inward and outward scans both honour a stop before the
        // first constructor, even if they would decline this face.
        // The outward scan takes a single loop. The top has two.
        let wall = body
            .faces()
            .find(|f| crate::thin::outward_plane(*f).is_some_and(|(_, n)| n.x > 0.99))
            .unwrap()
            .id();
        for (id, d) in [(id, -0.5), (wall, 0.5)] {
            let ask = super::super::Request::Motion(Motion::Offset(Length::from_mm(d)));
            let mut low = PlainCx::with_budget(1);
            assert!(matches!(
                recess(&body, id, ask, None, &mut low.cx(&doc)),
                Err(OffsetError::Exhausted)
            ));
            assert_eq!(low.charged(), 2);
            let mut stopped = PlainCx::new();
            let cx = &mut stopped.cx(&doc);
            cx.stop.set();
            assert!(matches!(
                recess(&body, id, ask, None, cx),
                Err(OffsetError::Stopped)
            ));
            assert_eq!(stopped.charged(), 0);
        }
        for tilt in [0., 1e-14] {
            let frame = Frame::new(
                centre - Vec3::Z * 0.5 - Vec3::X * if tilt > 0. { 1e14 } else { 2. },
                Vec3::Z + Vec3::X * tilt,
                Vec3::Y,
            )
            .unwrap();
            let target = Surface::Plane(scx_surface::Plane::new(frame));
            let with = [(id, target.clone())];
            let out = recess(
                &body,
                id,
                super::super::Request::Supports(&with),
                Some(&target),
                cx,
            )
            .unwrap();
            assert_eq!(out.is_some(), tilt == 0.);
        }
    }
}
