// Written for solidcorex. Apache-2.0.
//! The end of a blend round a cylinder moves along the blend from the
//! corner where the cylinder's wall stops. The cylinder was not seen
//! beside that end: the wall beyond the corner bounded the material as
//! far as the cap. Past the corner there is no wall to meet, so the end
//! stops on the cylinder and a strip of it shows, down to the cap.
//!
//! What the move gains or loses lies between the two places of the end,
//! the cylinder, the blend's other rail and the two heights of the rails.
//! On a bar and at a bore's mouth that is material put back. At the foot
//! of a boss it is material of the blend taken off.
use super::step_bevel::{EPS, Strip, line, neighbour};
use super::{
    Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface, Vec3, step_bevel,
};
use crate::thin::outward_plane;
use scx_brep::{Edge, EdgeId, EdgeShape, Face, FaceSide, Vertex};
use scx_curve::{Circle, Curve};
use scx_num::{
    fmath,
    frame::{Frame, Sense},
    units::Length,
    vector2d::Point2,
    vector3d::Point3,
};
use scx_planar::Segment;

/// The frame of a blend that turns about an axis, its section a chord or
/// a quarter circle between the rails: the meridian stays within the
/// rectangle of the two rails.
fn turned(s: &Surface) -> Option<&Frame> {
    match s {
        Surface::Cone(c) => Some(c.frame()),
        Surface::Torus(t) => Some(t.frame()),
        _ => None,
    }
}

fn circle(e: Edge<'_>) -> Option<(&Circle, f64)> {
    match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } => Some((c, interval.length())),
        _ => None,
    }
}

/// Whether a cylinder's face has the material within the cylinder, as a
/// bar has, or round it, as a bore. Neither the way its chart runs nor
/// which side is its front matters. `None` for another surface, and where
/// not just one side is solid.
fn holds(f: Face<'_>) -> Option<bool> {
    let Surface::Cylinder(c) = f.surface() else {
        return None;
    };
    let solid = |side| f.shell(side).region().is_solid();
    let back = solid(FaceSide::Back);
    (back != solid(FaceSide::Front)).then_some(back == (c.sense() == Sense::Forward))
}

/// The arc between `host` and the blend that leaves `from`, not back
/// along `last`, and the blend's face there.
fn rail<'a>(
    b: &'a Brep,
    from: Vertex<'a>,
    last: Option<EdgeId>,
    host: FaceId,
    blend: &Surface,
    visit: &mut impl FnMut() -> Option<()>,
) -> Option<(Edge<'a>, FaceId)> {
    let bx = b.bounding_box()?;
    for e in from.edges() {
        visit()?;
        if Some(e.id()) == last || circle(e).is_none() || !e.fins().any(|f| f.face == host) {
            continue;
        }
        let Some(other) = neighbour(b, e, host) else {
            continue;
        };
        if scx_surface::same_surface(other.surface(), blend, &bx, b.resolution()) {
            return Some((e, other.id()));
        }
    }
    None
}

/// Whether that circle turns through more than `need` toward `way`, over
/// as many arcs as a seam leaves it. `seen` takes the blend's faces.
fn reaches<'a>(
    b: &'a Brep,
    from: Vertex<'a>,
    host: FaceId,
    blend: &Surface,
    (way, need): (Vec3, f64),
    seen: &mut Vec<FaceId>,
    visit: &mut impl FnMut() -> Option<()>,
) -> Option<bool> {
    let (first, _) = rail(b, from, None, host, blend, visit)?;
    let (c, _) = circle(first)?;
    let along = c.frame().z().as_vec() * c.sense().sign();
    let ahead = along.cross(from.point() - c.frame().origin()).dot(way);
    if (ahead > 0.) != (first.start().id() == from.id()) {
        return Some(false);
    }
    let zone = b.resolution().zone().mm() / c.radius().mm();
    let (mut at, mut last, mut turned) = (from, None, 0.);
    while turned <= need + zone {
        let Some((e, f)) = rail(b, at, last, host, blend, visit) else {
            return Some(false);
        };
        seen.push(f);
        turned += circle(e)?.1.abs();
        at = if e.start().id() == at.id() {
            e.end()
        } else {
            e.start()
        };
        last = Some(e.id());
    }
    Some(true)
}

/// The one face of `asks`, such an end, moved by its distance: the face
/// offset makes the direct move. `None` where the ask is not one.
pub(crate) fn offset(
    b: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let &[(id, d)] = asks else {
        return Ok(None);
    };
    if b.face(id).is_none_or(|f| f.uses().count() != 3) {
        return Ok(None);
    }
    let made = step_bevel::travel(b, id, Request::Motion(Motion::Offset(d)), None, cx)?;
    Ok(made.map(super::own))
}

pub(super) fn plan(
    b: &Brep,
    f: Face<'_>,
    n: Vec3,
    d: f64,
    visit: &mut impl FnMut() -> Option<()>,
) -> Option<Strip> {
    let zone = b.resolution().zone().mm();
    if f.loops().len() != 1 || f.uses().count() != 3 || b.lumps().count() != 1 {
        return None;
    }
    // The end's three neighbours: the blend, the cap it leaves and the
    // wall that ends at the corner.
    let (mut blend, mut cap, mut wall) = (None, None, None);
    for u in f.uses() {
        visit()?;
        let g = neighbour(b, u.edge(), f.id())?;
        if turned(g.surface()).is_some() {
            blend = Some(g);
        }
    }
    let blend = blend?;
    let turn = turned(blend.surface())?;
    let axis = turn.z().as_vec();
    if n.dot(axis).abs() > EPS {
        return None;
    }
    for u in f.uses() {
        let e = u.edge();
        let g = neighbour(b, e, f.id())?;
        let Some((_, m)) = outward_plane(g) else {
            continue;
        };
        if line(e) && m.cross(axis).length() <= EPS {
            cap = Some((g, e));
        } else if line(e) && m.dot(axis).abs() <= EPS {
            wall = Some((g, e));
        }
    }
    let ((cap, across), (wall, upright)) = (cap?, wall?);
    let shared = |v: Vertex<'_>| across.ends().contains(&v.id());
    let (foot, corner) = match (shared(upright.start()), shared(upright.end())) {
        (true, false) => (upright.start(), upright.end()),
        (false, true) => (upright.end(), upright.start()),
        _ => return None,
    };
    let far = if across.start().id() == foot.id() {
        across.end()
    } else {
        across.start()
    };
    // Beyond the corner the wall goes on beside the cylinder.
    let mut post = None;
    for e in corner.edges() {
        visit()?;
        if e.id() != upright.id()
            && line(e)
            && let Some(g) =
                neighbour(b, e, wall.id()).filter(|_| e.fins().any(|x| x.face == wall.id()))
            && let Surface::Cylinder(c) = g.surface()
        {
            post = Some((g, c));
        }
    }
    let (post, c) = post?;
    let off = c.frame().origin() - turn.origin();
    if c.frame().z().as_vec().cross(axis).length() > EPS
        || (off - axis * off.dot(axis)).length() > zone
    {
        return None;
    }
    // Across the ends' planes: x along the way out of the material, z
    // from the cap to the corner, and the corner at a positive y.
    let origin = c.frame().origin() + axis * (foot.point() - c.frame().origin()).dot(axis);
    let rise = (corner.point() - foot.point()).dot(axis);
    let mut frame = Frame::new(origin, axis * rise.signum(), n)?;
    let mut span = (0., rise.abs());
    if frame.to_local(corner.point()).y < 0. {
        frame = Frame::new(origin, -frame.z().as_vec(), n)?;
        span = (-rise.abs(), 0.);
    }
    let (rim, _) = rail(b, far, None, cap.id(), blend.surface(), visit)?;
    let (r, s) = (c.radius().mm(), circle(rim)?.0.radius().mm());
    let from = frame.to_local(corner.point()).x;
    let to = from + d;
    if from.abs().max(to.abs()) >= r.min(s) - zone || rise.abs() <= zone || (r - s).abs() <= zone {
        return None;
    }
    if let Surface::Torus(t) = blend.surface()
        && ((t.minor().mm() - rise.abs()).abs() > zone
            || (t.minor().mm() - (r - s).abs()).abs() > zone)
    {
        return None;
    }
    let on = |r: f64, x: f64| Point2::new(x, ((r - x) * (r + x)).sqrt());
    let close = |p: Point3, w: Point2| {
        let v = frame.to_local(p);
        (Point2::new(v.x, v.y) - w).length() <= zone
    };
    if !close(corner.point(), on(r, from))
        || !close(foot.point(), on(r, from))
        || !close(far.point(), on(s, from))
    {
        return None;
    }
    // Another face of the cylinder with the material on the same side, as
    // the bar's far side, is a limit of the strip and never cuts into it.
    let held = holds(post)?;
    let mut local = vec![f.id(), cap.id(), wall.id()];
    let bx = b.bounding_box()?;
    for g in b.faces() {
        visit()?;
        if holds(g) == Some(held)
            && scx_surface::same_surface(g.surface(), post.surface(), &bx, b.resolution())
        {
            local.push(g.id());
        }
    }
    // Both rails must go on past the end's new place.
    let way = n * d.signum();
    for (at, host, r) in [(corner, post, r), (far, cap, s)] {
        let need = (fmath::acos(to / r) - fmath::acos(from / r)).abs();
        if !reaches(
            b,
            at,
            host.id(),
            blend.surface(),
            (way, need),
            &mut local,
            visit,
        )? {
            return None;
        }
    }
    let (low, high) = (from.min(to), from.max(to));
    let (inner, outer) = (r.min(s), r.max(s));
    let centre = Point2::new(0., 0.);
    let [p, q, t, u] = [
        on(inner, low),
        on(inner, high),
        on(outer, high),
        on(outer, low),
    ];
    let top = if low < 0. && high > 0. {
        outer
    } else {
        t.y.max(u.y)
    };
    Some(Strip {
        frame,
        span: scx_make::Span::new(Length::from_mm(span.0), Length::from_mm(span.1)),
        edges: vec![
            Segment::arc(centre, p, q, Sense::Reversed),
            Segment::line(q, t),
            Segment::arc(centre, t, u, Sense::Forward),
            Segment::line(u, p),
        ],
        old: upright.ends(),
        bounds: [
            (n, low, high),
            (frame.y().as_vec(), p.y.min(q.y), top),
            (frame.z().as_vec(), span.0, span.1),
        ],
        local,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_brep::{Document, op::PlainCx};
    use scx_nurbs_surface::ParamAxis;

    /// `b` with the face `f` recorded the other way round: its chart
    /// reversed, its sides swapped.
    fn turned_over(b: &Brep, f: FaceId, doc: Document) -> Brep {
        let mut d = b.edit();
        d.edit_face(f, |r| {
            r.surface = r.surface.reversed(ParamAxis::V).0;
            r.sides.swap(0, 1);
            for l in &mut r.loops {
                l.uses.reverse();
                for u in &mut l.uses {
                    u.sense = match u.sense {
                        Sense::Forward => Sense::Reversed,
                        Sense::Reversed => Sense::Forward,
                    };
                }
            }
        })
        .unwrap();
        d.write_pcurves(f, &doc).unwrap();
        d.finish_checking_all(&doc).unwrap().0
    }

    /// Which side is solid and the chart's sense name the side of the
    /// material together, neither one alone.
    #[test]
    fn a_cylinders_material_side_is_read_whatever_its_record() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let mm = Length::from_mm;
        let on = Frame::new(Point3::new(0., 0., -1.), Vec3::Z, Vec3::X).unwrap();
        let bar = scx_make::cylinder(&on, mm(2.), mm(9.), cx).unwrap().body;
        let corner = Frame::new(Point3::new(-5., -5., 0.), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&corner, [mm(10.), mm(10.), mm(3.)], cx)
            .unwrap()
            .body;
        let bored = scx_boolean::boolean(&block, &bar, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let round = |b: &Brep| {
            let mut faces = b
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cylinder(_)));
            faces.next().unwrap().id()
        };
        let record = |b: &Brep| {
            let f = b.face(round(b)).unwrap();
            let Surface::Cylinder(c) = f.surface() else {
                unreachable!()
            };
            (c.sense(), f.shell(FaceSide::Back).region().is_solid())
        };
        let mut seen = Vec::new();
        for (b, within) in [(&bar, true), (&bored, false)] {
            let other = turned_over(b, round(b), doc);
            for b in [b, &other] {
                assert_eq!(holds(b.face(round(b)).unwrap()), Some(within));
                seen.push(record(b));
            }
        }
        // All four records occur: with the back solid in both, the bar's
        // sense and the bore's differ.
        for sense in [Sense::Forward, Sense::Reversed] {
            for back in [false, true] {
                assert!(seen.contains(&(sense, back)), "{seen:?}");
            }
        }
        let flat = bar
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)))
            .unwrap();
        assert_eq!(holds(flat), None);
    }
}
