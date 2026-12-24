// Written for solidcorex. Apache-2.0.
//! A section across the rulings of a straight extrusion. Extend its
//! selected end beyond the entire requested section before cutting.
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Surface};
use crate::OffsetDefect;
use scx_brep::{
    Entity, FaceSide, Origin, Origins, PartError,
    op::{Removed, Report, Warning, WarningKind},
};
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

/// A disconnected boss can project above the new plane as well.
/// Locate the offcut against the original bevel, or the ridge exposed
/// by healing it. Reject missing or ambiguous ownership.
fn offcut(
    original: &Brep,
    stock: &Done<Moved>,
    id: FaceId,
    cut: &scx_boolean::Sides,
    front: &[scx_brep::RegionId],
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<scx_brep::RegionId> {
    let mut owner = None;
    let mut note = |face: FaceId| {
        let f = cut.done.body.face(face)?;
        for side in [FaceSide::Front, FaceSide::Back] {
            let part = f.shell(side).region().id();
            if front.binary_search(&part).is_ok()
                && owner.replace(part).is_some_and(|old| old != part)
            {
                return None;
            }
        }
        Some(())
    };
    if stock.body.face(id).is_some() {
        for fid in cut.done.changes.faces.kept(id) {
            tick()?;
            note(fid)?;
        }
    } else {
        for (edge, _) in &stock.changes.edges.created {
            tick()?;
            for next in cut.done.changes.edges.kept(*edge) {
                tick()?;
                for fin in cut.done.body.edge(next)?.fins() {
                    tick()?;
                    note(fin.face)?;
                }
            }
        }
    }
    let part = owner?;
    // A bridge above the cutter can connect the waste to another
    // post. Even a unique owner need not be local to this bevel.
    let local = bevel_faces(original, id, stock, cut, tick)?;
    let mut section = false;
    for face in cut.done.body.faces() {
        tick()?;
        let [a, b] = [FaceSide::Front, FaceSide::Back].map(|s| face.shell(s).region());
        let other = if a.id() == part {
            b
        } else if b.id() == part {
            a
        } else {
            continue;
        };
        if other.is_solid() {
            if section || front.binary_search(&other.id()).is_ok() {
                return None;
            }
            section = true;
        } else if !local.contains(&face.id()) {
            return None;
        }
    }
    section.then_some(part)
}

/// Only the bevel, its supports and the flanks across the round's
/// rulings can bound the waste. Follow them through both the optional
/// healing step and the split, including pieces with a new identity.
fn bevel_faces(
    original: &Brep,
    id: FaceId,
    stock: &Done<Moved>,
    cut: &scx_boolean::Sides,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<BTreeSet<FaceId>> {
    let mut walls = BTreeSet::from([id]);
    for u in original.face(id)?.uses() {
        tick()?;
        let wall = u.edge().fins().find(|fin| fin.face != id)?.face;
        if walls.insert(wall) && matches!(original.face(wall)?.surface(), Surface::Cylinder(_)) {
            for v in original.face(wall)?.uses() {
                tick()?;
                if matches!(
                    v.edge().shape(),
                    scx_brep::EdgeShape::Curve {
                        curve: scx_curve::Curve::Line(_),
                        ..
                    }
                ) {
                    let flank = v.edge().fins().find(|fin| fin.face != wall)?.face;
                    if matches!(original.face(flank)?.surface(), Surface::Plane(_)) {
                        walls.insert(flank);
                    }
                }
            }
        }
    }
    let mut local = BTreeSet::new();
    for wall in walls {
        tick()?;
        for raised in stock.changes.faces.kept(wall) {
            tick()?;
            local.extend(cut.done.changes.faces.kept(raised));
        }
    }
    Some(local)
}

fn section(
    raised: Done<Moved>,
    id: FaceId,
    target: &Surface,
    behind: bool,
    cap: Option<(super::Request<'_>, Option<&Brep>)>,
    cx: &mut Cx<'_>,
    mut budget: scx_brep::op::StepBudget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let (request, isolated) = cap.map_or((None, None), |(ask, local)| (Some(ask), local));
    let cut = super::stage(
        cx,
        &mut budget,
        |cx| {
            scx_boolean::split(&raised.body, &scx_boolean::Tool::Surface(target), cx)
                .map_err(OffsetError::Boolean)
        },
        |s| Some(&s.done.report),
    )?;
    let (keep, front) = if behind {
        (&cut.back, &cut.front)
    } else {
        (&cut.front, &cut.back)
    };
    if keep.is_empty() {
        return Err(OffsetError::NoSolid);
    }
    // Selecting both sides of a remote cut would leave an internal
    // partition. Only subtract the solid attached to this selection.
    let selected;
    let take = if let Some(original) = isolated {
        selected = [scan(cx, &mut budget, |tick| {
            offcut(original, &raised, id, &cut, front, tick)
        })?
        .ok_or_else(|| super::topology(&[id]))?];
        &selected[..]
    } else {
        keep.as_slice()
    };
    let (part, changes) = cut.done.body.part(take, cx.doc).map_err(|e| match e {
        PartError::TableFull(t) => OffsetError::Defect(OffsetDefect::Table(t)),
        PartError::Unfinished(u) => OffsetError::Defect(OffsetDefect::Finish(u.cause)),
        _ => OffsetError::NoSolid,
    })?;
    let mut made = if isolated.is_some() {
        let clipped = super::stage(
            cx,
            &mut budget,
            |cx| {
                scx_boolean::boolean(&raised.body, &part, scx_boolean::BooleanOp::Subtract, cx)
                    .map_err(OffsetError::Boolean)
            },
            |d| Some(&d.report),
        )?;
        raised.then(clipped.kind())
    } else {
        raised
            .then(cut.done.kind())
            .then(Done::new(part, changes, Report::empty(0)))
    };
    // A cut creates its own plane. It replaces the picked support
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
    // The cutter supplies its own plane frame. Reapply an explicit
    // replacement to every retained cap before checking the result.
    if let Some(request) = request {
        made = super::support_chart(made, id, request, cx, &mut budget)?;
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
            (t.frame().origin() - p).dot(n)
        }
        _ => return Ok(None),
    };
    if !d.is_finite() || d.abs() <= b.resolution().zone().mm() {
        return Ok(None);
    }
    // Both the clearance test and the section must use the same
    // plane. A tiny tilt about a distant origin can change the cut.
    if let Some(target) = moved
        && !super::parallel_target(b, face.surface(), target, n * d)
    {
        return Ok(None);
    }
    // The plane asked for, as it will be stored.
    let translated;
    let target = if let super::Request::Supports([(_, target)]) = request {
        target
    } else {
        translated = face
            .surface()
            .transformed(&scx_num::math::Affine::translation(n * d))
            .map_err(|_| super::topology(&[id]))?
            .0;
        &translated
    };
    let Surface::Plane(plane) = target else {
        return Ok(None);
    };
    let normal = plane.frame().z().as_vec();
    let behind = normal.dot(n) > 0.;
    let to = (
        plane.frame().origin(),
        if behind { normal } else { -normal },
    );
    let mut budget = cx.budget();
    let event = scan(cx, &mut budget, |tick| {
        flat::event(b, id, (p, n), to, d, tick)
    })?;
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
    let isolated = matches!(event, Some(flat::Event::Isolated));
    let lift = match &event {
        Some(flat::Event::Lift(end) | flat::Event::Clear(end, ..)) => Some(*end),
        _ => None,
    };
    let remove = lift.unwrap_or(id);
    let stock = if lift.is_some()
        || (isolated && d > 0.)
        || matches!(event, Some(flat::Event::Shorten | flat::Event::Gone(_)))
    {
        // Rejoin the wall before cutting. The original plane would
        // truncate the new section on the outward stroke.
        let mut healed = super::stage(
            cx,
            &mut budget,
            |cx| {
                scx_local::delete_faces(b, &[remove], cx)
                    .map(Done::kind)
                    .map_err(|e| match e {
                        scx_local::LocalError::Stopped => OffsetError::Stopped,
                        other => OffsetError::Local(other),
                    })
            },
            |v| Some(&v.report),
        )?;
        if let Some(flat::Event::Gone(left)) = event {
            if let Some(left) = left {
                healed = without(healed, id, left, cx)?;
            }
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
    // Lifting the fixed end reunites the chord on the axial
    // side. Move the picked support there and trim it back to
    // the original fixed plane.
    if remove != id {
        let kept = stock.changes.faces.kept(id);
        let [picked] = kept.as_slice() else {
            return Err(super::topology(&[id]));
        };
        // An end that goes altogether needs to travel no further than
        // clear of the other plane.
        let (target, left, goes) = match event {
            Some(flat::Event::Clear(_, clear, left)) => (clear, left, true),
            _ => (target.clone(), None, false),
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
        let cap = b.face(remove).ok_or_else(|| super::topology(&[id]))?;
        let made = section(
            stock.then(moved),
            remove,
            cap.surface(),
            cap.shell(FaceSide::Back).region().is_solid(),
            None,
            cx,
            budget,
        )?;
        // The section only looks for the fixed plane it cuts at.
        if goes
            && made
                .as_ref()
                .is_some_and(|m| !m.changes.faces.kept(id).is_empty())
        {
            return Err(super::topology(&[id]));
        }
        return match (made, left) {
            (Some(made), Some(left)) => without(made, id, left, cx).map(Some),
            (made, _) => Ok(made),
        };
    }
    section(
        stock,
        id,
        target,
        behind,
        Some((request, isolated.then_some(b))),
        cx,
        budget,
    )
}

/// `healed` with the segment under the resolution that the moved flat
/// `id` would still cut, recorded on the body and named in the report.
fn without(
    mut healed: Done<Moved>,
    id: FaceId,
    left: Removed,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    // perf: only here, one edit that touches no entity.
    let mut draft = healed.body.edit();
    draft.note_removed(left);
    healed.body = draft
        .finish(cx.doc)
        .map_err(|u| OffsetError::Defect(OffsetDefect::Finish(u.cause)))?
        .0;
    healed.report.warnings.push(Warning {
        entity: Entity::Face(id),
        kind: WarningKind::FeatureRemoved { how: left.how },
    });
    healed.report.warnings.sort();
    Ok(healed)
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
