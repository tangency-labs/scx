// Written for solidcorex. Apache-2.0.
//! A trimmed spline panel against a ribbon with one exact polynomial edge.
//! For any two stations along that edge there is a projection D in our
//! pencil for which both stations coincide. Each D is monotone across the
//! support and strictly separating along the ribbon's whole cross-section.
//! Thus every common point is within a bounded distance of the actual
//! shared edge. All inequalities are sufficient only.
use super::controls::{X, hull, iv, vec};
use super::surface_joint::line;
use scx_brep::{EdgeShape, Face, Use, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
    vector2d::Point2,
    vector3d::Vec3,
};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{
    NurbsSurface,
    ParamAxis::{U, V},
};
type Net = NurbsSurface<3>;
fn regular(n: &Net) -> bool {
    std::ptr::eq(n, n.formula())
        && [U, V].into_iter().all(|a| {
            let k = n.knots(a);
            let p = n.degree(a);
            p > 0
                && n.period(a).is_none()
                && n.knot_vector(a).is_clamped()
                && k.get(1..k.len() - 1)
                    .is_some_and(|k| k.windows(p + 1).all(|s| s.first() < s.last()))
        })
        && n.weights()
            .is_none_or(|w| w.points().iter().all(|&x| x > 0. && x.is_finite()))
}
fn point(n: &Net, i: usize, j: usize) -> Option<(X, I)> {
    let p = n.weighted_points().unwrap_or_else(|| n.points());
    let w = if let Some(w) = n.weights() {
        iv(*w.get(i, j)?)
    } else {
        iv(1.)
    };
    Some((hull(vec(*p.get(i, j)?), vec(*n.points().get(i, j)?) * w), w))
}
// Bound ||S_u||, ||S_v|| by differentiating (H - O w) / w.
fn speeds(n: &Net, o: X) -> Option<[I; 2]> {
    let a = n.points().nrows();
    let b = n.points().ncols();
    let mut m = 0f64;
    let mut w = 1f64;
    let mut h = [0f64; 2];
    let mut wt = [0f64; 2];
    for i in 0..a {
        for j in 0..b {
            let (p, z) = point(n, i, j)?;
            let p = p - o * z;
            m = m.max((p.norm() / z).hi);
            w = w.min(z.lo);
            for (s, k, i2, j2, c) in [(0, i, i + 1, j, U), (1, j, i, j + 1, V)] {
                if i2 == a || j2 == b {
                    continue;
                }
                let (q, t) = point(n, i2, j2)?;
                let p2 = q - o * t;
                let d = n.degree(c);
                let knots = n.knots(c);
                let span = iv(*knots.get(k + d + 1)?) - iv(*knots.get(k + 1)?);
                if span.lo <= 0. {
                    return None;
                }
                let scale = iv(d as f64) / span;
                *h.get_mut(s)? = (*h.get(s)?).max(((p2 - p).norm() * scale).hi);
                *wt.get_mut(s)? = (*wt.get(s)?).max((iv((t - z).mag()) * scale).hi);
            }
        }
    }
    let v = super::controls::stencil(|s| Some((iv(*h.get(s)?) + iv(m) * iv(*wt.get(s)?)) / iv(w)))?;
    v.iter().all(|x| x.is_finite()).then_some(v)
}
// For fixed v, the row points of a rational spline in u are
// H_i(v)/w_i(v). The inequality below bounds every coefficient of
// the symmetrized product D.(H_{i+1} w_i - H_i w_{i+1}). Row points
// are therefore ordered. Positive-weight knot insertion preserves
// that order (each new point is between adjacent old ones).
fn ordered(
    n: &Net,
    dir: f64,
    d: [X; 2],
    o: X,
    f: Face<'_>,
    edge: &NurbsCurve<3>,
    rail: Use<'_>,
    limit: I,
    loss: [I; 2],
) -> Option<()> {
    let bounds = f.uv_whole()?;
    let ku = n.knots(U);
    let kv = n.knots(V);
    // Only a band containing the target level must be ordered. Clipping
    // each scalar control to this band commutes with the order predicate
    // (not with interpolation). Inserting one knot keeps the clipped
    // values ordered because each inserted value lies between neighbours.
    // Keep the trim (or its certified separating target) strictly
    // inside the open band in each projection.
    let UseGeom::Pcurve {
        curve: Curve2::Nurbs(pc),
        ..
    } = rail.geom()
    else {
        return None;
    };
    if pc.knots() != edge.knots() || pc.degree() != edge.degree() {
        return None;
    }
    let mut bands = vec![None; n.points().ncols()];
    if limit.lo <= 0.
        || !limit.is_finite()
        || d.iter()
            .any(|a| !(a.norm().lo > 0. && a.norm().is_finite()))
    {
        return None;
    }
    let a = n.points().nrows();
    let b = n.points().ncols();
    let mut last = vec![];
    for i in 0..a {
        let mut row = vec![];
        for j in 0..b {
            let (p, z) = point(n, i, j)?;
            row.push((d.map(|v| v.dot(p - o * z) * iv(dir)), z));
        }
        if i > 0 && (*ku.get(i)?) <= bounds.x_max() && (*ku.get(i + n.degree(U))?) >= bounds.x_min()
        {
            for j in 0..b {
                let end = *kv.get(j + n.degree(V) + 1)?;
                if end < bounds.y_min() {
                    continue;
                }
                for k in j..(j + 1 + n.degree(V)).min(b) {
                    if (*kv.get(k)?) >= end || (*kv.get(k)?) > bounds.y_max() {
                        continue;
                    }
                    let metric = |v: &[([I; 2], I)], r: usize, w: &[([I; 2], I)]| {
                        Some(
                            *v.get(j)?.0.get(r)? * w.get(k)?.1 + *v.get(k)?.0.get(r)? * w.get(j)?.1,
                        )
                    };
                    for r in 0..2 {
                        let delta = metric(&row, r, &last)? - metric(&last, r, &row)?;
                        if !delta.is_finite() {
                            return None;
                        }
                        if delta.lo < 0. {
                            // A negative term matters only in a span where both bases
                            // are active and the two clipped row values might reverse.
                            let p = n.degree(V);
                            for c in k.max(p)..=(j + p).min(b - 1) {
                                if (*kv.get(c)?) >= (*kv.get(c + 1)?)
                                    || (*kv.get(c)?) > bounds.y_max()
                                    || (*kv.get(c + 1)?) < bounds.y_min()
                                {
                                    continue;
                                }
                                // Compare at the exact v of the chosen edge point.
                                // The UV excursion bound pays for the separate displacement
                                // from the query ordinate to this ordinate.
                                if (*bands.get(c)?).is_none() {
                                    let span = edge.degree();
                                    let mut bound = None;
                                    for jj in span..pc.points().len() {
                                        if (*pc.knots().get(jj)?) >= (*pc.knots().get(jj + 1)?) {
                                            continue;
                                        }
                                        let u = pc.points().get(jj - span..=jj)?;
                                        let (start, end) = (*kv.get(c)?, *kv.get(c + 1)?);
                                        if u.iter().all(|x| x[1] < start)
                                            || u.iter().all(|x| x[1] > end)
                                        {
                                            continue;
                                        }
                                        for &x in edge.points().get(jj - span..=jj)? {
                                            let x = vec(x) - o;
                                            let z = d.map(|axis| x.dot(axis) * iv(dir));
                                            bound = Some(bound.map_or(z, |b: [I; 2]| {
                                                [z[0].hull(b[0]), z[1].hull(b[1])]
                                            }));
                                        }
                                    }
                                    let Some(v) = bound else { continue };
                                    *bands.get_mut(c)? = Some(super::controls::stencil(|s| {
                                        let margin = (limit * (*d.get(s)?).norm() * iv(2.)).hi;
                                        Some(
                                            *v.get(s)? + I::new(-margin, margin)
                                                - *loss.get(s)? * iv(dir),
                                        )
                                    })?);
                                }
                                let band: [I; 2] = (*bands.get(c)?)?;
                                let mut below = true;
                                let mut above = true;
                                for s in c - p..=c {
                                    let (x, u) = last.get(s)?;
                                    let (y, w) = row.get(s)?;
                                    below &= (*x.get(r)? / *u).hi <= band.get(r)?.lo;
                                    above &= (*y.get(r)? / *w).lo >= band.get(r)?.hi;
                                }
                                if !below && !above {
                                    return None;
                                }
                            }
                        }
                    }
                }
            }
        }
        last = row;
    }
    Some(())
}
// Follow a constant-v ray out of the region in the adverse direction.
// If it exits on the shared curve, no UV error is needed. Else the
// crossing point on the boundary is within a signed U excursion and
// an absolute V excursion of a rail point. Such a point is either one
// endpoint or follows by continuity from its v being between the two
// endpoint ordinates. Include the straight joins between uses.
fn uv_bound(w: Face<'_>, rail: Use<'_>, dir: f64, speed: [I; 2]) -> Option<I> {
    let (b, a, c) = line(rail)?;
    let dir = iv(dir);
    let mut err = 0f64;
    let mut cap = |p: Point2<I>| {
        let side = |h: Point2<I>, dv: f64| {
            speed[0] * iv(((h.x - p.x) * dir).hi.max(0.)) + speed[1] * iv(dv)
        };
        let dv = (iv(a.y.hi.min(c.y.hi)) - p.y)
            .hi
            .max((p.y - iv(a.y.lo.max(c.y.lo))).hi)
            .max(0.);
        let mut delta = side(b, dv).hi;
        for h in [a, c] {
            delta = delta.min(side(h, (h.y - p.y).mag()).hi);
        }
        err = err.max(delta);
    };
    let uses = w.uses().collect::<Vec<_>>();
    for i in 0..uses.len() {
        let (p, l, _) = line(*uses.get(i)?)?;
        let (_, _, r) = line(*uses.get((i + uses.len() - 1) % uses.len())?)?;
        if (*uses.get(i)?).edge().id() != rail.edge().id() {
            cap(p);
        }
        cap(Point2::new(l.x.hull(r.x), l.y.hull(r.y)));
    }
    err.is_finite().then_some(iv(err))
}
// Every point on the strip, including slanted trimmed ends, has
// dist(t, [lo, hi]) <= leak + rate*h, h in [0,1] measured inward.
fn overflow(f: Face<'_>, lo: f64, hi: f64, at: f64, other: f64) -> Option<(I, I)> {
    let width = iv(other) - iv(at);
    let mut leak = 0f64;
    let mut rate = 0f64;
    let mut feed = |x: I, y: I| {
        let v = (y - iv(at)) / width;
        let err = (iv(lo) - x).hi.max((x - iv(hi)).hi).max(0.);
        if v.lo <= 0. {
            leak = leak.max(err);
        } else {
            rate = rate.max((iv(err) / iv(v.lo)).hi);
        }
    };
    for u in f.uses() {
        let (r, a, b) = line(u)?;
        feed(a.x, a.y);
        feed(b.x, b.y);
        match u.geom() {
            UseGeom::Pcurve {
                curve: Curve2::Line(_),
                ..
            } => {}
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(q),
                interval,
            } if q.degree() == 1
                && q.points().len() == 2
                && q.domain().min() <= interval.min()
                && q.domain().max() >= interval.max() => {}
            _ => feed(r.x, r.y),
        }
    }
    Some((iv(leak), iv(rate)))
}
#[derive(Clone, Copy)]
struct Guide {
    pen: [X; 2],
    speed: I,
}
fn guide(q: &NurbsCurve<3>, w: &Net, dir: f64, cross: Vec3<f64>, blend: f64) -> Option<Guide> {
    let xyz = |v: &[f64; 3]| Vec3::from_array(*v);
    let x = (xyz(q.points().last()?) - xyz(q.points().first()?))
        .normalized()?
        .as_vec();
    let transverse = |d: Vec3<f64>| {
        (d - x * d.dot(x))
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec)
    };
    let wc = w.points().ncols() / 2;
    let y =
        transverse(xyz(w.points().get(w.points().nrows() - 1, wc)?) - xyz(w.points().get(0, wc)?))?
            * dir;
    let z = transverse(cross)?;
    let axis = x.map(iv);
    let bisector = (y - z * blend).normalized()?.as_vec().map(iv);
    let mut k: Option<I> = None;
    let mut speed = 0f64;
    for (i, p) in q.points().windows(2).enumerate() {
        let v = vec(*p.get(1)?) - vec(*p.first()?);
        let d = v.dot(axis);
        if !d.lo.is_finite() || d.lo <= 0. {
            return None;
        }
        let r = v.dot(bisector) / d;
        k = Some(k.map_or(r, |q| q.hull(r)));
        let t = iv(*q.knots().get(i + q.degree() + 1)?) - iv(*q.knots().get(i + 1)?);
        if t.lo <= 0. {
            return None;
        }
        speed = speed.max((v.norm() * iv(q.degree() as f64) / t).hi);
    }
    let k = k?;
    if !(k.is_finite() && speed.is_finite()) {
        return None;
    }
    Some(Guide {
        pen: [k.lo, k.hi].map(|k| bisector - axis * iv(k)),
        speed: iv(speed),
    })
}
// At fixed t, the ribbon is a positive-weight rational Bezier arc.
// Its displacement is a positive combination of column displacements.
// For a whole t-span use H_j(t)-w_j(t)E(t) in homogeneous form.
// Replace E(t) by the matching control point in each coefficient
// and include the covariance remainder before testing direction.
fn arrows(n: &Net, q: &NurbsCurve<3>, col: usize, pen: [X; 2]) -> Option<(I, I)> {
    let p = n.degree(U);
    let a = n.points().nrows();
    let mut slope = f64::INFINITY;
    let mut magnitude = 0f64;
    let mut wt = 1f64;
    for i in p..a {
        if (*n.knots(U).get(i)?) == (*n.knots(U).get(i + 1)?) {
            continue;
        }
        let edge = q
            .points()
            .get(i - p..=i)?
            .iter()
            .copied()
            .map(vec)
            .reduce(hull)?;
        for j in 0..n.points().ncols() {
            if j == col {
                continue;
            }
            let mut delta = None;
            let mut weights = None;
            for r in i - p..=i {
                let (h, w) = point(n, r, j)?;
                let v = vec(*q.points().get(r)?) * w - h;
                delta = Some(delta.map_or(v, |t| hull(t, v)));
                weights = Some(weights.map_or(w, |t: I| t.hull(w)));
            }
            let w = weights?;
            wt = wt.min(w.lo);
            let v = (delta? + (edge + (-edge)) * iv((w - iv(w.mid())).mag())) / w;
            for d in pen {
                let rise = v.dot(d);
                if !rise.lo.is_finite() || rise.lo <= 0. {
                    return None;
                }
                slope = slope.min(rise.lo);
            }
            magnitude = magnitude.max(v.norm().hi);
        }
    }
    if !slope.is_finite() || !magnitude.is_finite() {
        return None;
    }
    Some((iv(slope) * iv(wt), iv(magnitude) / iv(slope)))
}
// A clipped projection is only a sufficient bound. Both orders share
// one capped attempt, charged even on a short grant.
const WORK: u64 = 1 << 14;
pub(in crate::cross) fn prove(
    a: Face<'_>,
    b: Face<'_>,
    shared: &[scx_brep::EdgeId],
    limit: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    if !limit.is_finite() || limit <= 0. {
        return None;
    }
    let mut share = Budget::new(budget.remaining().min(WORK));
    let ok = trial(a, b, shared, limit, zone, &mut share, stop);
    budget.record(share.used().min(WORK));
    ok.filter(|()| share.used() <= share.limit())
}
fn trial(
    a: Face<'_>,
    b: Face<'_>,
    shared: &[scx_brep::EdgeId],
    limit: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let nets = [a.surface().exact_net()?, b.surface().exact_net()?];
    if nets.iter().all(|n| n.degree(U) < 2 || n.degree(V) < 2) {
        return None;
    }
    for (face, n) in [a, b].into_iter().zip(nets) {
        super::trims_read(face.uses().map(Use::geom), &mut super::paid(budget, stop))?;
        if face.record().is_bounded_region() != Some(true)
            || face.uses().any(|u| super::super::seam(u.edge(), face))
        {
            return None;
        }
        budget.charge(n.points().points().len() as u64).ok()?;
    }
    match shared {
        [] => apart(a, b, limit, zone, budget, stop),
        &[id] => adjacent(a, b, id, limit, zone, budget, stop)
            .or_else(|| adjacent(b, a, id, limit, zone, budget, stop))
            .map(|_| ()),
        _ => None,
    }
}
fn adjacent(
    w: Face<'_>,
    f: Face<'_>,
    id: scx_brep::EdgeId,
    allowed: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let n = f.surface().exact_net()?;
    let m = w.surface().exact_net()?;
    if m.degree(U) < 2 || m.degree(V) < 2 || n.degree(V) + 1 != n.points().ncols() {
        return None;
    }
    let edge = w.uses().find(|t| t.edge().id() == id)?;
    if edge.edge().fins().len() != 2 {
        return None;
    }
    let EdgeShape::Curve {
        curve: Curve::Nurbs(q),
        interval,
    } = edge.edge().shape()
    else {
        return None;
    };
    let UseGeom::Pcurve {
        curve: Curve2::Nurbs(pc),
        interval: tr,
    } = edge.geom()
    else {
        return None;
    };
    if pc.degree() == 0
        || !pc.knot_vector().is_clamped()
        || pc
            .knots()
            .get(1..pc.knots().len() - 1)?
            .windows(pc.degree() + 1)
            .any(|a| a.first() == a.last())
        || tr != interval
        || q.knots() != n.knots(U)
        || q.degree() != n.degree(U)
        || q.weights().is_some()
        || pc.weights().is_some()
        || pc.domain().min() > tr.min()
        || pc.domain().max() < tr.max()
        || tr.min() < q.domain().min()
        || tr.max() > q.domain().max()
    {
        return None;
    }
    let cost = (m.points().points().len() as u64)
        .checked_mul(m.degree(V) as u64 + 1)?
        .checked_add(n.points().points().len() as u64)?;
    budget.charge(cost.checked_mul(3)?).ok()?;
    stop.check().ok()?;
    if !regular(n) || !regular(m) {
        return None;
    }
    for (face, g) in [(w, m), (f, n)] {
        let b = face.uv_whole()?;
        if g.domain().intersect(b)? != b
            || face.loops().len() != 1
            || !face.loops().next()?.record().is_outer(face.surface())?
        {
            return None;
        }
    }
    let col = [0, n.degree(V)].into_iter().find(|&j| {
        n.weighted_points()
            .unwrap_or_else(|| n.points())
            .column(j)
            .is_some_and(|p| p.eq(q.points()))
            && n.weights()
                .is_none_or(|w| w.column(j).is_some_and(|mut c| c.all(|&v| v == 1.)))
    })?;
    let dir = if pc
        .point((tr.min() + tr.max()) * 0.5, scx_nurbs::Approach::Above)
        .ok()?[0]
        < w.uv_whole()?.mid().x
    {
        1.
    } else {
        -1.
    };
    let o = vec(*q.points().first()?);
    let n0 = n.points().nrows() / 2;
    let cross = Vec3::from_array(*n.points().get(n0, n.degree(V) - col)?)
        - Vec3::from_array(*n.points().get(n0, col)?);
    let (Guide { pen, speed }, (slope, ratio)) = [1., 0.25, 4.].into_iter().find_map(|blend| {
        stop.check().ok()?;
        let g = guide(q, m, dir, cross, blend)?;
        ordered(m, dir, g.pen, o, w, q, edge, iv(allowed), [iv(0.); 2])?;
        Some((g, arrows(n, q, col, g.pen)?))
    })?;
    let uv = uv_bound(w, edge, dir, speeds(m, o)?)?;
    let at = n.domain().y_min();
    let other = n.domain().y_max();
    let (at, other) = if col == 0 { (at, other) } else { (other, at) };
    let (leak, rate) = overflow(f, tr.min(), tr.max(), at, other)?;

    let limit = iv(allowed) * iv(0.05);
    let norm = iv(pen[0].norm().hi.max(pen[1].norm().hi));
    // Let lambda be the total rational Bernstein weight off the
    // shared column. lambda >= min(1,min_weight)*h, since the base
    // column has unit weights and (1-h)^degree <= 1-h. Projection
    // bounds lambda times the smallest column displacement. Convert
    // that back to 3D and walk to the clipped edge when necessary.
    let max = norm * (uv + limit);
    let bound = max * ratio + speed * (leak + rate * max / slope);
    if !bound.hi.is_finite() || bound.hi > allowed || !allowed.is_finite() {
        return None;
    }
    // The pair has already reserved a separate bounded attempt. Ask
    // only for the polynomial trim bound inside it. A miss returns to
    // the surface search without a second generic edge search.
    let recorded = crate::gaps::allowance(edge, zone);
    if !(recorded.is_finite() && limit.lo.is_finite() && limit.lo > 0.) {
        return None;
    }
    if recorded > limit.lo {
        let upper = crate::gaps::compose::joint_upper(m, q, pc, *interval, limit.lo, budget, stop)?;
        if !upper.is_finite() || upper > limit.lo {
            return None;
        }
    }
    Some(bound.hi)
}

// Two independent panels whose contact curves admit the same polynomial
// basis. No slab metadata, normal matching or assumed tangency is needed.
fn panel(f: Face<'_>) -> Option<(&Net, Use<'_>, &NurbsCurve<3>, f64)> {
    let m = f.surface().exact_net()?;
    if m.degree(U) < 2
        || m.degree(V) < 2
        || f.loops().len() != 1
        || !f.loops().next()?.record().is_outer(f.surface())?
    {
        return None;
    }
    let b = f.uv_whole()?;
    if m.domain().intersect(b)? != b || !regular(m) {
        return None;
    }
    f.uses().find_map(|edge| {
        let EdgeShape::Curve {
            curve: Curve::Nurbs(q),
            interval,
        } = edge.edge().shape()
        else {
            return None;
        };
        let UseGeom::Pcurve {
            curve: Curve2::Nurbs(pc),
            interval: tr,
        } = edge.geom()
        else {
            return None;
        };
        if pc.degree() == 0
            || !pc.knot_vector().is_clamped()
            || pc
                .knots()
                .get(1..pc.knots().len() - 1)?
                .windows(pc.degree() + 1)
                .any(|a| a.first() == a.last())
            || tr != interval
            || q.degree() == 0
            || !q.knot_vector().is_clamped()
            || q.knots()
                .get(1..q.knots().len() - 1)?
                .windows(q.degree() + 1)
                .any(|a| a.first() == a.last())
            || q.weights().is_some()
            || pc.weights().is_some()
            || pc.domain().min() > tr.min()
            || pc.domain().max() < tr.max()
            || tr.min() < q.domain().min()
            || tr.max() > q.domain().max()
        {
            return None;
        }
        let dir = if pc
            .point((tr.min() + tr.max()) * 0.5, scx_nurbs::Approach::Above)
            .ok()?[0]
            < b.mid().x
        {
            1.
        } else {
            -1.
        };
        Some((m, edge, q.as_ref(), dir))
    })
}
fn apart(
    f: Face<'_>,
    g: Face<'_>,
    allowed: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let (a, t, q, d) = panel(f)?;
    let (b, u, r, e) = panel(g)?;
    if q.knots() != r.knots() || q.degree() != r.degree() {
        return None;
    }
    for n in [a, b] {
        let cost = (n.points().points().len() as u64)
            .checked_mul(n.degree(V) as u64 + 1)?
            .checked_add(q.points().len() as u64)?;
        budget.charge(cost).ok()?;
        stop.check().ok()?;
    }
    let wc = b.points().ncols() / 2;
    let cross = (Vec3::from_array(*b.points().get(b.points().nrows() - 1, wc)?)
        - Vec3::from_array(*b.points().get(0, wc)?))
        * e;
    let o = vec(*q.points().first()?);
    let limit = iv(crate::gaps::allowance(t, zone).max(crate::gaps::allowance(u, zone)));
    let uv = uv_bound(f, t, d, speeds(a, o)?)? + uv_bound(g, u, e, speeds(b, o)?)?;
    // A separating level can be placed between the two rails at
    // every station. Only the excess over the two lift allowances,
    // UV excursion and required separation can be used. Move each
    // level toward the other by strictly less than half that excess.
    // In particular, proving the clipped order nowhere assumes that
    // the whole wall remains monotone far beyond the strip.
    let pen = guide(q, a, d, cross, 1.)?.pen;
    let mut min = [f64::INFINITY; 2];
    for (&p, &q) in q.points().iter().zip(r.points()) {
        let v = vec(p) - vec(q);
        for k in [0, 1] {
            let diff = (*pen.get(k)?).dot(v);
            if !diff.is_finite() {
                return None;
            }
            *min.get_mut(k)? = (*min.get(k)?).min(diff.lo);
        }
    }
    let mut loss = [iv(0.); 2];
    for k in [0, 1] {
        let required = (*pen.get(k)?).norm() * (uv + limit + limit + iv(allowed));
        let spare = iv(*min.get(k)?) - required;
        if !spare.lo.is_finite() || spare.lo <= 0. {
            return None;
        }
        *loss.get_mut(k)? = iv((iv(spare.lo) / iv(2.)).lo.next_down());
        // Compare both shifts with the lower bound on the spare itself.
        // Adding them back to a much larger required distance can round
        // all the way up to the separation even for a strict inequality.
        let shift = *loss.get(k)?;
        if !(shift.lo >= 0. && (shift + shift).hi < spare.lo) {
            return None;
        }
    }
    ordered(a, d, pen, o, f, q, t, limit, loss)?;
    ordered(b, e, pen.map(|axis| -axis), o, g, r, u, limit, loss)?;
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net as Controls;
    #[test]
    fn the_interior_of_a_ribbon_must_leave_the_shared_trace() {
        let knot = || KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let edge =
            NurbsCurve::new(knot(), vec![[0.; 3], [0.5, 0., 0.], [1., 0., 0.]], None).unwrap();
        let pen = [vec([0., 1., 0.]); 2];
        for sign in [1., -1.] {
            let test = |y| {
                let mut p = Vec::new();
                for x in [0., 0.5, 1.] {
                    p.extend([[x, 0., 0.], [x, y * sign, 0.], [x, -sign, 0.]]);
                }
                let net = Net::new(knot(), knot(), Controls::new(3, 3, p).unwrap(), None).unwrap();
                arrows(&net, &edge, 0, pen.map(|d| d * iv(sign)))
            };
            assert!(test(-0.5).is_some());
            assert!(test(0.).is_none());
            assert!(test(0.1).is_none());
        }
    }
}

#[cfg(test)]
mod panels;
