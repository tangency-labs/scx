// Written for solidcorex. Apache-2.0.
//! A closed extruded wall with two conic ends, open or capped. A
//! plane cuts each ruling once. Move the end control polygons by those
//! same affine maps, keeping the old extent and the seam's two lifts.
use super::{
    Affine, Brep, Curve, Cx, Done, EdgeId, EdgeShape, FaceId, Line, LocalDefect, LocalError, Plane,
    Point3, Report, Surface, UseGeom, Vec3,
};
use scx_nurbs_surface::ParamAxis;
use std::sync::Arc;

struct Ring<'a> {
    edge: scx_brep::Edge<'a>,
    uv: f64,
    plane: Plane,
}
fn ring<'a>(b: &'a Brep, u: &scx_brep::EdgeUse, along: ParamAxis) -> Option<Ring<'a>> {
    let edge = b.edge(u.edge)?;
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return None;
    };
    if edge.start().id() != edge.end().id() {
        return None;
    }
    let frame = match curve {
        Curve::Ellipse(e) => e.frame(),
        Curve::Circle(c) => c.frame(),
        _ => return None,
    };
    let UseGeom::Pcurve { curve, interval } = &u.geom else {
        return None;
    };
    let span = curve.enclose_over(interval.min(), interval.max());
    let a = if along == ParamAxis::V {
        span.y
    } else {
        span.x
    };
    let uv = if along == ParamAxis::V {
        curve.point(interval.min()).y
    } else {
        curve.point(interval.min()).x
    };
    if (a.hi - a.lo) > 64. * f64::EPSILON * uv.abs().max(1.) {
        return None;
    }
    Some(Ring {
        edge,
        uv,
        plane: Plane::new(*frame),
    })
}

// Project on the end plane along the axis. Keep the map invertible
// off the end by preserving distances measured along a ruling.
fn onto(plane: &Plane, target: &Plane, axis: Vec3) -> Option<Affine> {
    let n = target.frame().z().as_vec();
    let m = plane.frame().z().as_vec();
    if n.dot(axis).abs() <= 64. * f64::EPSILON || m.dot(axis).abs() <= 64. * f64::EPSILON {
        return None;
    }
    let h = m / m.dot(axis) - n / n.dot(axis);
    let vec = |v: Vec3| v + axis * v.dot(h);
    let p = plane.frame().origin();
    let q = p + axis * ((target.frame().origin() - p).dot(n) / n.dot(axis));
    let a = Affine::from_axes(
        vec(Vec3::X),
        vec(Vec3::Y),
        vec(Vec3::Z),
        q - vec(p - Point3::ORIGIN),
    );
    a.is_finite().then_some(a)
}

#[derive(Clone, Copy)]
pub(crate) enum Edit<'a> {
    Mate(EdgeId, &'a Plane),
    Move(Affine),
    Caps(&'a [(FaceId, Surface)]),
}
/// Moving either or both cutting planes uses the same ruling maps as
/// moving a free rim. No extra faces may be silently left behind.
pub(crate) fn caps<C>(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<C>>, LocalError> {
    if with.is_empty() || with.len() > 2 || body.resolution() != cx.doc.resolution() {
        return Ok(None);
    }
    let mut wall = None;
    for (f, target) in with {
        let Some(cap) = body.face(*f) else {
            return Ok(None);
        };
        let (Surface::Plane(p), Surface::Plane(q)) = (cap.surface(), target) else {
            return Ok(None);
        };
        if p.frame().z().as_vec().dot(*q.frame().z()) <= super::TANGENT_ANGLE
            || cap.loops().len() != 1
            || cap.uses().count() != 1
        {
            return Ok(None);
        }
        let Some(edge) = cap.uses().next().map(scx_brep::Use::edge) else {
            return Ok(None);
        };
        let Some(peer) = edge.fins().find(|f2| f2.face != *f) else {
            return Ok(None);
        };
        if edge.fins().len() != 2 || wall.replace(peer.face).is_some_and(|id| id != peer.face) {
            return Ok(None);
        }
    }
    let Some(id) = wall else { return Ok(None) };
    edit(body, id, Edit::Caps(with), cx)
}

pub(crate) fn edit<C>(
    body: &Brep,
    id: FaceId,
    by: Edit<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<C>>, LocalError> {
    let Some(face) = body.face(id) else {
        return Ok(None);
    };
    let Surface::Nurbs(net) = face.surface() else {
        return Ok(None);
    };
    let [lp] = face.record().loops.as_slice() else {
        return Ok(None);
    };
    if lp.uses.len() != 4 {
        return Ok(None);
    }
    let along = if net.points().ncols() == 2 {
        ParamAxis::V
    } else if net.points().nrows() == 2 {
        ParamAxis::U
    } else {
        return Ok(None);
    };
    if net.degree(along) != 1 {
        return Ok(None);
    }
    let mut ends = Vec::new();
    let mut seam = None;
    for u in &lp.uses {
        let Some(e) = body.edge(u.edge) else {
            return Ok(None);
        };
        if e.fins().len() == 2 && e.fins().all(|x| x.face == id) {
            if seam.replace(u.edge).is_some_and(|s| s != u.edge) {
                return Ok(None);
            }
            continue;
        }
        let Some(end) = ring(body, u, along) else {
            return Ok(None);
        };
        let cap = match e.fins().len() {
            1 => None,
            2 => {
                let Some(cap) = e
                    .fins()
                    .find(|f| f.face != id)
                    .and_then(|f| body.face(f.face))
                else {
                    return Ok(None);
                };
                if !matches!(cap.surface(), Surface::Plane(_))
                    || (matches!(by, Edit::Move(_))
                        && (cap.loops().len() != 1 || cap.uses().count() != 1))
                {
                    return Ok(None);
                }
                Some(cap.id())
            }
            _ => return Ok(None),
        };
        ends.push((end, cap));
    }
    let ([(a, first), (b, second)], Some(seam)) =
        (ends.as_slice(), seam.and_then(|e| body.edge(e)))
    else {
        return Ok(None);
    };
    if a.edge.id() == b.edge.id()
        || a.edge.start().id() == b.edge.start().id()
        || !seam.ends().contains(&a.edge.start().id())
        || !seam.ends().contains(&b.edge.start().id())
    {
        return Ok(None);
    }
    let EdgeShape::Curve {
        curve: Curve::Line(l),
        interval,
    } = seam.shape()
    else {
        return Ok(None);
    };
    let Some((_, direction)) = l.direction().length_and_unit() else {
        return Ok(None);
    };
    let axis = direction.as_vec();
    let mapping = |end: &Ring<'_>, cap: Option<FaceId>| -> Option<Affine> {
        match by {
            Edit::Mate(edge, target) if edge == end.edge.id() && cap.is_none() => {
                onto(&end.plane, target, axis)
            }
            Edit::Caps(with) => {
                let Some((_, Surface::Plane(target))) = with.iter().find(|(f, _)| Some(*f) == cap)
                else {
                    return Some(Affine::IDENTITY);
                };
                onto(&end.plane, target, axis)
            }
            Edit::Move(map) => {
                let Some(f) = cap else { return Some(map) };
                let Surface::Plane(base) = body.face(f)?.surface() else {
                    return None;
                };
                let Surface::Plane(image) = Surface::Plane(end.plane).transformed(&map).ok()?.0
                else {
                    return None;
                };
                Some(onto(&image, base, map.apply_vec(axis))? * map)
            }
            Edit::Mate(..) => Some(Affine::IDENTITY),
        }
    };
    let (Some(lower), Some(upper)) = (mapping(a, *first), mapping(b, *second)) else {
        return Ok(None);
    };
    if lower == Affine::IDENTITY && upper == Affine::IDENTITY {
        return Ok(None);
    }
    let dom = net.domain();
    let (lo, hi, count) = if along == ParamAxis::V {
        (dom.min().y, dom.max().y, net.points().nrows())
    } else {
        (dom.min().x, dom.max().x, net.points().ncols())
    };
    let mut points = net.points().clone();
    let mut budget = cx.budget();
    let tol = body.resolution().zone().mm();
    let travel = match by {
        Edit::Move(m) => m,
        Edit::Mate(..) | Edit::Caps(_) => Affine::IDENTITY,
    };
    for i in 0..count {
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        budget.charge(1).map_err(scx_curve::CurveError::Exhausted)?;
        let at = |j| {
            if along == ParamAxis::V {
                (i, j)
            } else {
                (j, i)
            }
        };
        let get = |j| {
            let (r, c) = at(j);
            points.get(r, c).copied().map(Point3::from_array)
        };
        let (Some(p), Some(q)) = (get(0), get(1)) else {
            return Ok(None);
        };
        if let Some(weights) = net.weights() {
            let w = |j| {
                let (r, c) = at(j);
                weights.get(r, c)
            };
            if w(0) != w(1) {
                return Ok(None);
            }
        }
        let d = q - p;
        if d.cross(axis).length() > tol || a.uv == b.uv {
            return Ok(None);
        }
        let old = |t: f64| p + d * ((t - lo) / (hi - lo));
        let pa = lower.apply(old(a.uv));
        let pb = upper.apply(old(b.uv));
        let delta = pb - pa;
        let h = delta.dot(travel.apply_vec(d)) * (b.uv - a.uv).signum();
        if !h.is_finite() || h <= tol * d.length() {
            return Ok(None);
        }
        for (j, t) in [lo, hi].into_iter().enumerate() {
            let (r, c) = at(j);
            let Some(slot) = points.row_mut(r).and_then(|row| row.get_mut(c)) else {
                return Ok(None);
            };
            *slot = (pa + delta * ((t - a.uv) / (b.uv - a.uv))).to_array();
        }
    }
    let Ok(updated) = net.with_points(points) else {
        return Ok(None);
    };
    let mut draft = body.edit();
    draft.face_mut(id).ok_or(LocalDefect::Boundary)?.surface = Surface::Nurbs(Arc::new(updated));
    for (end, map) in [(a, lower), (b, upper)] {
        if map == Affine::IDENTITY {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = end.edge.shape() else {
            return Ok(None);
        };
        let (curve, shift) = curve.transformed(&map)?;
        let Some(interval) = shift.extent(*interval) else {
            return Ok(None);
        };
        let edge = end.edge.id();
        draft.edge_mut(edge).ok_or(LocalDefect::Boundary)?.shape =
            EdgeShape::Curve { curve, interval };
        let vertex = end.edge.start();
        draft
            .vertex_mut(vertex.id())
            .ok_or(LocalDefect::Boundary)?
            .point = map.apply(vertex.point());
        let Some(Some(())) = draft.edit_face(id, |f| {
            let u = f
                .loops
                .first_mut()?
                .uses
                .iter_mut()
                .find(|u| u.edge == edge)?;
            let UseGeom::Pcurve { curve, .. } = &u.geom else {
                return None;
            };
            u.geom = UseGeom::Pcurve {
                curve: curve.reparametrized(shift)?,
                interval,
            };
            Some(())
        }) else {
            return Ok(None);
        };
    }
    let point = |v| {
        if v == a.edge.start().id() {
            lower.apply(a.edge.start().point())
        } else {
            upper.apply(b.edge.start().point())
        }
    };
    let p = point(seam.start().id());
    let q = point(seam.end().id());
    let dir = (q - p) / (interval.max() - interval.min());
    let start = p - dir * interval.min();
    let line = Line::through(start, start + dir)?;
    draft
        .edge_mut(seam.id())
        .ok_or(LocalDefect::Boundary)?
        .shape = EdgeShape::Curve {
        curve: line.into(),
        interval: *interval,
    };
    for (cap, map) in [(*first, lower), (*second, upper)] {
        let Some(id) = cap else { continue };
        let mut refresh = map != Affine::IDENTITY;
        if let Edit::Caps(with) = by
            && let Some((_, p)) = with.iter().find(|(f, _)| *f == id)
        {
            draft.face_mut(id).ok_or(LocalDefect::Boundary)?.surface = p.clone();
            refresh = true;
        }
        if refresh {
            draft
                .write_pcurves(id, cx.doc)
                .map_err(LocalDefect::Pcurves)?;
        }
    }
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|e| LocalDefect::Finish(e.cause))?;
    let findings = cx
        .metered(&mut budget, |cx| {
            scx_check::check_since(&made, body, &[], cx, scx_check::Scope::Full)
        })
        .map_err(|e| match e {
            scx_check::CheckError::Cancelled => LocalError::Stopped,
            scx_check::CheckError::Exhausted { limit } => LocalError::from(
                scx_curve::CurveError::Exhausted(scx_num::budget::Exhausted { limit }),
            ),
            _ => LocalDefect::Boundary.into(),
        })?;
    if !findings.is_clean() {
        return Ok(None);
    }
    Ok(Some(Done::new(made, changes, Report::empty(budget.used()))))
}
