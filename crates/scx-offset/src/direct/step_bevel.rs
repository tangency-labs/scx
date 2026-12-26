// Written for solidcorex. Apache-2.0.
//! A bevel travelling along an exterior cylinder can run off the end
//! of the flat wall. In a normal section one end continues around the
//! stationary corner and the other stays on the same circular branch.
//! The material gained or lost is the extrusion of the strip between
//! these sections, including the circular arc, over the common height.
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface, Vec3, tick};
use crate::thin::outward_plane;
use scx_brep::{Edge, EdgeShape, Face, FaceSide, Origin, Origins};
use scx_curve::Curve;
use scx_num::{
    frame::{Frame, Sense},
    math::Affine,
    units::Length,
    vector2d::Point2,
    vector3d::Point3,
};
use scx_planar::{Region, Segment};

pub(super) const EPS: f64 = 128. * f64::EPSILON;

pub(super) fn line(edge: Edge<'_>) -> bool {
    matches!(
        edge.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    )
}

/// The material between two places of a face.
pub(super) struct Strip {
    pub(super) frame: Frame,
    pub(super) span: scx_make::Span,
    pub(super) edges: Vec<Segment>,
    pub(super) old: [scx_brep::VertexId; 2],
    /// The faces it may touch.
    pub(super) local: Vec<FaceId>,
    /// Directions from the frame's origin, and its extent along each.
    pub(super) bounds: [(Vec3, f64, f64); 3],
}

pub(super) fn neighbour<'a>(b: &'a Brep, e: Edge<'_>, id: FaceId) -> Option<Face<'a>> {
    if e.fins().len() != 2 {
        return None;
    }
    b.face(e.fins().find(|f| f.face != id)?.face)
}

// A corner on a cap must be joined directly to the moving rail.
// Before the event their common generator covers the entire height.
// After it, only the part outside this height remains.
fn corner<'a>(
    b: &'a Brep,
    wall: Face<'_>,
    rail: Edge<'_>,
    axis: Vec3,
    before: bool,
    visit: &mut impl FnMut() -> Option<()>,
) -> Option<(Point3, Face<'a>, Vec3)> {
    let (_, u) = outward_plane(wall)?;
    let zone = b.resolution().zone().mm();
    for run in wall.uses() {
        visit()?;
        let e = run.edge();
        if e.id() == rail.id() || !line(e) {
            continue;
        }
        let Some(other) = neighbour(b, e, wall.id()) else {
            continue;
        };
        let Some((_, v)) = outward_plane(other) else {
            continue;
        };
        if u.dot(v).abs() > EPS || v.dot(axis).abs() > EPS {
            continue;
        }
        for (a, z) in [(e.start(), e.end()), (e.end(), e.start())] {
            for (p, q) in [(rail.start(), rail.end()), (rail.end(), rail.start())] {
                let along = q.point() - p.point();
                let at = a.point() - p.point();
                let rise = (z.point() - a.point()).dot(along.normalized()?.as_vec());
                if at.dot(axis).abs() > zone
                    || (before && rise <= along.length() + zone)
                    || (!before && rise >= -zone)
                {
                    continue;
                }
                if a.id() == p.id() {
                    return Some((a.point(), other, v));
                }
                for g in p.edges() {
                    visit()?;
                    if g.ends().contains(&a.id())
                        && line(g)
                        && g.fins().any(|f| f.face == wall.id())
                    {
                        return Some((a.point(), other, v));
                    }
                }
            }
        }
    }
    None
}

fn plan(
    b: &Brep,
    f: Face<'_>,
    n: Vec3,
    d: f64,
    visit: &mut impl FnMut() -> Option<()>,
) -> Option<Strip> {
    let zone = b.resolution().zone().mm();
    if f.loops().len() != 1 {
        return None;
    }
    let mut ring = f.loops().next()?.uses().map(scx_brep::Use::edge);
    if ring.len() != 4 {
        return None;
    }
    let mut rails = [ring.next()?, ring.next()?, ring.next()?, ring.next()?];
    let i = rails.iter().position(|&e| {
        neighbour(b, e, f.id()).is_some_and(|g| matches!(g.surface(), Surface::Cylinder(_)))
    })?;
    rails.rotate_left(i);
    let [round, a, flat, z] = rails;
    if !rails.iter().copied().all(line) {
        return None;
    }
    let post = neighbour(b, round, f.id())?;
    let Surface::Cylinder(c) = post.surface() else {
        return None;
    };
    let axis = c.frame().z().as_vec();
    if n.dot(axis).abs() > EPS
        || post.shell(FaceSide::Front).region().is_solid() == (c.sense().sign() > 0.)
    {
        return None;
    }
    let wall = neighbour(b, flat, f.id())?;
    let (_, u) = outward_plane(wall)?;
    let caps = [neighbour(b, a, f.id())?, neighbour(b, z, f.id())?];
    if u.dot(axis).abs() > EPS
        || n.dot(u) <= EPS
        || caps
            .iter()
            .any(|&g| !outward_plane(g).is_some_and(|(_, v)| v.cross(axis).length() <= EPS))
    {
        return None;
    }
    let p = flat.start().point();
    let q = round.start().point();
    let before = (q - p).dot(u) > 0.;
    let (o, next, v) = corner(b, wall, flat, axis, before, visit)?;
    let (x, y) = if before { (u, v) } else { (v, u) };
    let frame = Frame::new(o, x.cross(y), x)?;
    let (nx, ny) = (n.dot(x), n.dot(y));
    if nx <= EPS || ny <= EPS {
        return None;
    }
    let h = (p - o).dot(n);
    let to = h + d;
    let (low, high) = if d > 0. { (h, to) } else { (to, h) };
    if (before && h > zone) || (!before && h < -zone) {
        return None;
    }
    // A previous edit may have left two exact circle trims meeting
    // at a degree-two vertex. A local retrim cannot pass this split.
    let crosses = low <= zone && high >= -zone;
    if !crosses {
        let mut split = false;
        'ends: for a in [round.start(), round.end()] {
            for e in a.edges() {
                visit()?;
                if !matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    }
                ) || !e.fins().any(|f| f.face == post.id())
                {
                    continue;
                }
                let v = if e.start().id() == a.id() {
                    e.end()
                } else {
                    e.start()
                };
                let t = (v.point() - o).dot(n);
                if t >= low - zone
                    && t <= high + zone
                    && v.edges().take(3).count() == 2
                    && v.edges().all(|edge| {
                        matches!(
                            edge.shape(),
                            EdgeShape::Curve {
                                curve: Curve::Circle(_),
                                ..
                            }
                        )
                    })
                {
                    split = true;
                    break 'ends;
                }
            }
        }
        if !split {
            return None;
        }
    }
    let origin = frame.to_local(c.frame().origin());
    let centre = Point2::new(origin.x, origin.y);
    let r = c.radius().mm();
    let section = |height: f64| {
        let a = if height.abs() <= zone {
            Point2::new(0., 0.)
        } else if height < 0. {
            Point2::new(0., height / ny)
        } else {
            Point2::new(height / nx, 0.)
        };
        let gap = nx * (a.x - centre.x) + ny * (a.y - centre.y);
        if gap <= zone || gap >= r - zone {
            return None;
        }
        let t = ((r - gap) * (r + gap)).sqrt();
        let tip = Point2::new(centre.x + nx * gap - ny * t, centre.y + ny * gap + nx * t);
        if tip.x <= a.x + zone
            || tip.y >= a.y - zone
            || tip.x <= centre.x + zone
            || tip.y <= centre.y + zone
        {
            return None;
        }
        Some((a, tip))
    };
    let (l, s) = section(low)?;
    let (k, t) = section(high)?;
    if (k - l).length() <= zone || (t - s).length() <= zone {
        return None;
    }
    let (pa, pb) = if d > 0. { (l, s) } else { (k, t) };
    let close = |p: Point3, w: Point2| {
        let v = frame.to_local(p);
        (Point2::new(v.x, v.y) - w).length() <= zone
    };
    if !close(p, pa)
        || !close(q, pb)
        || !close(flat.end().point(), pa)
        || !close(round.end().point(), pb)
    {
        return None;
    }
    let end = frame.to_local(flat.end().point()).z;
    let start = frame.to_local(p).z;
    let (lo, hi) = (start.min(end), start.max(end));
    if hi - lo <= zone || b.lumps().count() != 1 {
        return None;
    }
    // A quarter arc is monotone in both section coordinates. These
    // bounds enclose the entire strip, not only its straight rails.
    let local = vec![
        f.id(),
        wall.id(),
        post.id(),
        next.id(),
        caps[0].id(),
        caps[1].id(),
    ];
    let bounds = [
        (x, 0., s.x.max(t.x)),
        (y, s.y.min(t.y), 0.),
        (frame.z().as_vec(), lo, hi),
    ];
    let corner = Point2::new(0., 0.);
    let mut edges = vec![
        Segment::line(l, s),
        Segment::arc(centre, s, t, Sense::Reversed),
        Segment::line(t, k),
    ];
    if crosses && k != corner && l != corner {
        edges.push(Segment::line(k, corner));
        edges.push(Segment::line(corner, l));
    } else {
        edges.push(Segment::line(k, l));
    }
    Some(Strip {
        frame,
        old: round.ends(),
        local,
        bounds,
        span: scx_make::Span::new(Length::from_mm(lo), Length::from_mm(hi)),
        edges,
    })
}

// Query only branches of the face tree whose boxes can reach the
// strip. A rotated planar face can have a loose world box; its exact
// directional extrema occur on its finite edges.
fn clear(
    b: &Brep,
    strip: &Strip,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<bool, OffsetError> {
    let o = strip.frame.origin();
    let bounds = &strip.bounds;
    tick(cx, budget)?;
    let tree = b.face_tree();
    if !tree.unboxed().is_empty() {
        return Ok(false);
    }
    let zone = b.resolution().zone().mm();
    let separated = |bx: scx_num::extent3d::Extent3d| {
        bounds.iter().any(|&(axis, a, b)| {
            let [left, right] = bx.span_along(o, axis);
            right < a - zone || left > b + zone
        })
    };
    let mut todo: Vec<_> = tree.root().into_iter().collect();
    while let Some(node) = todo.pop() {
        tick(cx, budget)?;
        if separated(node.bounding_box()) {
            continue;
        }
        if let Some(kids) = node.children() {
            todo.extend(kids);
            continue;
        }
        for &(id, bx) in node.faces() {
            if strip.local.contains(&id) || separated(bx) {
                continue;
            }
            let Some(g) = b.face(id) else {
                return Ok(false);
            };
            // A curved face can bulge past its edges: its surface over its uv
            // box, in the strip's own directions, tells it clear or not.
            if !matches!(g.surface(), Surface::Plane(_)) {
                let apart = bounds.iter().any(|&(axis, a, b)| {
                    let at = axis.dot(o.to_vec());
                    scx_bodyq::face_range_along(g, axis)
                        .is_ok_and(|r| r.lo - at > b + zone || r.hi - at < a - zone)
                });
                if apart {
                    continue;
                }
                return Ok(false);
            }
            let mut range = [(f64::INFINITY, f64::NEG_INFINITY); 3];
            for u in g.uses() {
                tick(cx, budget)?;
                let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                    return Ok(false);
                };
                for (span, &(axis, _, _)) in range.iter_mut().zip(bounds) {
                    let Some((l, h)) =
                        scx_curve::circle_gap::distance_range(curve, *interval, o, axis)
                    else {
                        return Ok(false);
                    };
                    *span = (span.0.min(l), span.1.max(h));
                }
            }
            if !range
                .iter()
                .zip(bounds)
                .any(|(&(l, h), &(_, a, b))| l > b + zone || h < a - zone)
            {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

pub(super) fn travel(
    b: &Brep,
    id: FaceId,
    request: Request<'_>,
    target: Option<&Surface>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let invalid = || super::topology(&[id]);
    let f = b.face(id).ok_or_else(invalid)?;
    let Some((p, n)) = outward_plane(f) else {
        return Ok(None);
    };
    let d = match (request, target) {
        (Request::Motion(Motion::Offset(d)), _) => d.mm(),
        (_, Some(Surface::Plane(plane))) if plane.frame().z().as_vec().cross(n).length() <= EPS => {
            (plane.frame().origin() - p).dot(n)
        }
        _ => return Ok(None),
    };
    if !d.is_finite() || d.abs() <= b.resolution().zone().mm() {
        return Ok(None);
    }
    let mut budget = cx.budget();
    // A declined search is still charged to the following route.
    // Keep an interrupted search distinct from a geometric miss.
    let mut interrupted = None;
    let mut visit = || match tick(cx, &mut budget) {
        Ok(()) => Some(()),
        Err(e) => {
            interrupted = Some(e);
            None
        }
    };
    // A bevel has four edges, the end of a blend three.
    let found = if f.uses().count() == 3 {
        super::blend_end::plan(b, f, n, d, &mut visit)
    } else {
        plan(b, f, n, d, &mut visit)
    };
    let Some(strip) = found else {
        return interrupted.map_or(Ok(None), Err);
    };
    if !clear(b, &strip, cx, &mut budget)? {
        return Ok(None);
    }
    if let Some(target) = target
        && !super::parallel_target(b, f.surface(), target, n * d)
    {
        return Ok(None);
    }
    let region = Region::new(strip.edges, Vec::new(), b.resolution()).map_err(|_| invalid())?;
    let tool = cx
        .metered(&mut budget, |cx| {
            scx_make::extrude(&region, &strip.frame, strip.span, cx)
        })
        .map_err(|e| super::feature::construction(&e))?;
    let op = if d > 0. {
        scx_boolean::BooleanOp::Union
    } else {
        scx_boolean::BooleanOp::Subtract
    };
    let mut made: Done<Moved> = super::stage(
        cx,
        &mut budget,
        |cx| crate::shell::solid_boolean(b, &tool.body, op, cx).map_err(OffsetError::Boolean),
        |d| Some(&d.report),
    )?
    .kind();
    let plane = f
        .surface()
        .transformed(&Affine::translation(n * d))
        .map_err(|_| invalid())?
        .0;
    let bx = b.bounding_box().ok_or_else(invalid)?;
    for (g, src) in &mut made.changes.faces.created {
        if src.iter().any(|o| matches!(o, Origin::Operand(..)))
            && made.body.face(*g).is_some_and(|g| {
                scx_surface::same_surface(g.surface(), &plane, &bx, b.resolution())
            })
        {
            *src = Origins::new(vec![Origin::Face(id)]);
        }
    }
    if made.changes.faces.kept(id).len() != 1 || made.body.face(id).is_some() {
        return Err(invalid());
    }
    if d < 0. {
        let mut draft = made.body.edit();
        let mut joined = false;
        // Removing the strip can leave the former rail foot as a split
        // of one circle. Join only those two arcs when their intervals
        // admit an exact join. Preserve recorded splits otherwise.
        for id in strip.old {
            tick(cx, &mut budget)?;
            if let Some(v) = made.body.vertex(id)
                && v.edges().count() == 2
                && v.edges().all(|e| {
                    matches!(
                        e.shape(),
                        EdgeShape::Curve {
                            curve: Curve::Circle(_),
                            ..
                        }
                    )
                })
                && draft.join_curves_at(id, cx.doc).is_ok()
            {
                joined = true;
            }
        }
        if joined {
            tick(cx, &mut budget)?;
            let (body, changes) = draft.finish(cx.doc).map_err(|_| invalid())?;
            made = made.then(Done::new(body, changes, scx_brep::op::Report::empty(0)));
        }
    }
    made = super::support_chart(made, id, request, cx, &mut budget)?;
    crate::join::gate_in(&mut made.body, cx, &mut budget)?;
    // stage has already included any boolean work reported but
    // not charged to scratch. Include the final gate exactly once.
    made.report = scx_brep::op::Report {
        work: budget.used(),
        ..made.report
    };
    Ok(Some(made))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_brep::{Document, op::PlainCx};

    #[test]
    fn checking_the_planar_loops_spends_the_remaining_budget() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let mut body = scx_make::block(&Frame::WORLD, [Length::from_mm(1.); 3], &mut pc.cx(&doc))
            .unwrap()
            .body;
        // A face and its four boundary uses cost five. The second
        // face must stop before its planar region is reconstructed.
        let mut budget = scx_num::budget::Budget::new(5);
        let mut check = PlainCx::new();
        assert!(matches!(
            crate::join::gate_in(&mut body, &mut check.cx(&doc), &mut budget),
            Err(OffsetError::Exhausted)
        ));
        assert_eq!(budget.used(), 6);
        assert_eq!(budget.used(), check.charged());
        // Six faces plus their uses leave room for eleven of the
        // twelve edges. Even a block has to inspect the last edge.
        let mut budget = scx_num::budget::Budget::new(41);
        let mut check = PlainCx::new();
        assert!(matches!(
            crate::join::gate_in(&mut body, &mut check.cx(&doc), &mut budget),
            Err(OffsetError::Exhausted)
        ));
        assert_eq!(budget.used(), 42);
        assert_eq!(budget.used(), check.charged());
        let mut stopped = PlainCx::new();
        let mut cx = stopped.cx(&doc);
        cx.stop.set();
        let mut budget = scx_num::budget::Budget::unlimited();
        assert!(matches!(
            crate::join::gate_in(&mut body, &mut cx, &mut budget),
            Err(OffsetError::Stopped)
        ));
        assert_eq!(budget.used(), 0);
    }

    #[test]
    fn a_distant_origin_can_amplify_a_small_turn() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let b = scx_make::block(&Frame::WORLD, [Length::from_mm(1.); 3], &mut pc.cx(&doc))
            .unwrap()
            .body;
        let old = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let shift = Vec3::Z * 0.5;
        let origin = Point3::ORIGIN + shift + Vec3::X * 1e14;
        let frame = Frame::new(origin, Vec3::Z + Vec3::X * 1e-14, Vec3::Y).unwrap();
        let target = Surface::Plane(scx_surface::Plane::new(frame));
        assert!(!super::super::parallel_target(&b, &old, &target, shift));
    }
}
