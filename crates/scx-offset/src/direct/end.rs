// Written for solidcorex. Apache-2.0.
//! A section across the rulings of a straight extrusion. Extend its
//! selected end beyond the entire requested section before cutting.
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Surface};
use crate::OffsetDefect;
use scx_brep::{FaceSide, Origin, Origins, PartError, op::Report};
use std::collections::BTreeSet;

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
    if b.lumps().take(2).count() != 1 {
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
    section(raised, id, target, behind, cx, budget)
}

fn section(
    raised: Done<Moved>,
    id: FaceId,
    target: &Surface,
    behind: bool,
    cx: &mut Cx<'_>,
    mut budget: scx_brep::op::StepBudget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let cut = super::stage(
        cx,
        &mut budget,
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
    cx.metered(&mut budget, |cx| crate::join::gate(&made.body, cx))?;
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
    if d > 0. {
        return super::return_bevel::restore(b, id, p, n, d, request, cx);
    }
    let mut budget = cx.budget();
    let Some(cut) = scan(cx, &mut budget, |tick| crosses(b, face, p, n, d, tick))? else {
        return Ok(None);
    };
    if let Cut::Windows(count) = cut {
        // Only isolated inner loops meet the cut. Keep all other faces in
        // place. A split or a chart seam can still need a full section.
        match super::window::local(b, &[id], request, cx, &mut budget) {
            Ok(mut made)
                if made
                    .body
                    .face(id)
                    .is_some_and(|f| f.loops().len() == count + 1) =>
            {
                cx.metered(&mut budget, |cx| crate::join::gate(&made.body, cx))?;
                made.report = Report {
                    work: budget.used(),
                    ..made.report
                };
                return Ok(Some(made));
            }
            Ok(_)
            | Err(
                OffsetError::Unsupported(_) | OffsetError::Local(scx_local::LocalError::Refused(_)),
            ) => {}
            Err(e) => return Err(e),
        }
    }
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
    let behind = plane.frame().z().as_vec().dot(n) > 0.;
    let stock = Done::new(
        b.clone(),
        scx_brep::Changes::default(),
        Report::empty(budget.used()),
    );
    section(stock, id, target, behind, cx, budget)
}

fn edge_height(
    e: scx_brep::Edge<'_>,
    p: scx_num::vector3d::Point3,
    n: scx_num::vector3d::Vec3,
) -> Option<f64> {
    let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    // A plane cuts the conical lip in a hyperbola. Bound height in
    // the cut direction before boxing, even on rotated stock.
    if let scx_curve::Curve::Hyperbola(h) = curve {
        let frame = h.frame();
        let x = frame.x().as_vec().dot(n) * h.semi_x().mm();
        let y = frame.y().as_vec().dot(n) * h.semi_y().mm() * h.sense().sign();
        let height = |t: f64| (h.point(t) - p).dot(n);
        let (a, b) = (height(interval.min()), height(interval.max()));
        if !a.is_finite() || !b.is_finite() || !x.is_finite() || !y.is_finite() {
            return None;
        }
        let mut hi = a.max(b);
        // The derivative of x cosh(t) + y sinh(t) has at most one
        // zero. It gives a maximum only for x < -|y|.
        if x < -y.abs() {
            let t = 0.5 * (scx_num::fmath::ln(y - x) - scx_num::fmath::ln(-x - y));
            if !t.is_finite() {
                return None;
            }
            if t > interval.min() && t < interval.max() {
                let h = height(t);
                if !h.is_finite() {
                    return None;
                }
                hi = hi.max(h);
            }
        }
        return hi.is_finite().then_some(hi);
    }
    scx_curve::circle_gap::distance_range(curve, *interval, p, n)
        .map(|(_, hi)| hi)
        .or_else(|| Some(e.curve_box()?.span_along(p, n)[1]))
        .filter(|h| h.is_finite())
}

enum Cut {
    Section,
    Windows(usize),
}

/// Reserve a traversal of the trim before a B-rep query can
/// populate boundary caches. A face with many surviving loops
/// still pays for their uses when only one opening is edited.
pub(super) fn charge_trim(
    face: scx_brep::Face<'_>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<()> {
    for lp in face.loops() {
        tick()?;
        for _ in 0..lp.len() {
            tick()?;
        }
    }
    Some(())
}

fn crosses(
    b: &Brep,
    face: scx_brep::Face<'_>,
    p: scx_num::vector3d::Point3,
    n: scx_num::vector3d::Vec3,
    d: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Cut> {
    let zone = b.resolution().zone().mm();
    let mut pockets = BTreeSet::new();
    let mut walls = BTreeSet::new();
    let round = |f: scx_brep::Face<'_>| {
        let sign = match f.surface() {
            Surface::Sphere(s) => s.sense().sign(),
            Surface::Cylinder(s) => s.sense().sign(),
            Surface::Cone(s) => s.sense().sign(),
            _ => return false,
        };
        f.shell(FaceSide::Front).region().is_solid() == (sign > 0.)
    };
    for u in face.uses() {
        tick()?;
        let w = u.edge().fins().find(|f| f.face != face.id())?.face;
        let g = b.face(w)?;
        if matches!(g.surface(), Surface::Sphere(_) | Surface::Cone(_)) {
            if !round(g) {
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
            if !round(f) {
                return None;
            }
            pockets.insert(f.id());
        }
    }
    // A tolerance-level mouth left at first contact can open again
    // without replacing the plane. Every old inner loop must be a
    // window onto a distinct sphere, away from its equator.
    let mut near = BTreeSet::new();
    let mut isolated = pockets.len() + 1 == face.loops().len();
    if isolated {
        'rims: for lp in face.loops().skip(1) {
            tick()?;
            let mut wall = None;
            for u in lp.uses() {
                tick()?;
                for fin in u.edge().fins() {
                    tick()?;
                    if fin.face != face.id()
                        && wall.replace(fin.face).is_some_and(|id| id != fin.face)
                    {
                        isolated = false;
                        break 'rims;
                    }
                }
            }
            let Some((id, Surface::Sphere(s))) =
                wall.and_then(|id| Some((id, b.face(id)?.surface())))
            else {
                isolated = false;
                break;
            };
            let h = (p - s.frame().origin()).dot(n);
            isolated = pockets.contains(&id)
                && near.insert(id)
                && h >= s.radius().mm() - zone
                && h + d > zone;
            if !isolated {
                break;
            }
        }
    }
    // A round cavity can first meet the plane in its interior, with no
    // old rim to follow. Test the support point on the *trimmed* sphere
    // and its projection on the selected face, not just their boxes.
    let Surface::Plane(plane) = face.surface() else {
        return None;
    };
    charge_trim(face, tick)?;
    let bounds = face.bounding_box()?;
    let swept = bounds.union(scx_num::extent3d::Extent3d::from_corners(
        bounds.min() + n * d,
        bounds.max() + n * d,
    )?);
    // At planning time the face tree may not exist yet. Inspect
    // supports one at a time rather than building an index and a
    // list of all hits before a small allowance can stop the scan.
    for f in b.faces() {
        tick()?;
        let Surface::Sphere(s) = f.surface() else {
            continue;
        };
        if pockets.contains(&f.id()) || !round(f) {
            continue;
        }
        let pole = s.frame().origin() + n * s.radius().mm();
        let h = (pole - p).dot(n);
        if !(h < -zone && h > d + zone && swept.contains_point(pole, zone)) {
            continue;
        }
        charge_trim(f, tick)?;
        if f.contains_uv(s.invert(pole, None).foot().at) != Some(scx_brep::UvSide::Inside) {
            continue;
        }
        charge_trim(face, tick)?;
        if face.contains_uv(plane.invert(pole, None).foot().at) == Some(scx_brep::UvSide::Inside) {
            pockets.insert(f.id());
        }
    }
    // Keep an ordinary bevel on its own local path unless the
    // section also encounters the curved recess behind it.
    let mut curved = false;
    for &id in &pockets {
        tick()?;
        if b.face(id)
            .is_some_and(|f| !matches!(f.surface(), Surface::Cone(_)))
        {
            curved = true;
            break;
        }
    }
    if !curved || b.lumps().take(2).count() != 1 {
        return None;
    }
    // Linear height on a plane peaks on its boundary. The interior
    // of an inward-facing round wall cannot support the solid.
    for f in b.faces() {
        tick()?;
        if pockets.contains(&f.id()) {
            // An edge between two inward round walls has no planar
            // neighbour to check it. Bound that ridge here instead.
            for u in f.uses() {
                tick()?;
                // Seams and collapsed poles are internal to the spherical
                // chart. Only a rim shared with another face can end
                // this window on an existing boundary.
                if isolated
                    && u.edge()
                        .fins()
                        .any(|fin| fin.face != f.id() && fin.face != face.id())
                {
                    isolated = edge_height(u.edge(), p, n).is_some_and(|h| h < d - zone);
                }
                if u.edge()
                    .fins()
                    .any(|fin| fin.face != f.id() && pockets.contains(&fin.face))
                    && edge_height(u.edge(), p, n)? > zone
                {
                    return None;
                }
            }
            continue;
        }
        let local = f.id() == face.id() || walls.contains(&f.id());
        if !local {
            charge_trim(f, tick)?;
            if f.bounding_box()
                .is_some_and(|bx| bx.span_along(p, n)[1] < d - zone)
            {
                continue;
            }
        }
        // A trimmed cone is ruled. Even if its world box reaches
        // into the sweep, height along each generator is linear.
        if !matches!(f.surface(), Surface::Plane(_) | Surface::Cone(_)) {
            return None;
        }
        for u in f.uses() {
            tick()?;
            let hi = edge_height(u.edge(), p, n)?;
            if hi > zone || (!local && hi >= d - zone) {
                return None;
            }
        }
    }
    Some(if isolated {
        Cut::Windows(pockets.len())
    } else {
        Cut::Section
    })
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
