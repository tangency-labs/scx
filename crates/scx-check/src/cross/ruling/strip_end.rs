// Written for solidcorex. Apache-2.0.
//! A torus sector and the end of a rational strip. A plane through the
//! torus axis supports its full sector. Measure how far the strip may
//! reach across it, using a monotone end trim in the strip chart.
use super::super::quadratic_joint::{H, clip, iso};
use super::azimuth::{Sweep, unit};
use super::controls::{X, hull, iv};
use scx_brep::{EdgeShape, Face, Use, UseGeom};
use scx_curve::Curve2;
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
};
use scx_nurbs::Approach::Above;
use scx_nurbs_surface::ParamAxis::{U, V};
use scx_surface::Surface;
fn torus(w: Face<'_>, u: f64) -> Option<(X, X, I)> {
    let Surface::Torus(t) = w.surface() else {
        return None;
    };
    let uv = w.uv_whole()?;
    let center = t.frame().origin().to_vec().map(iv);
    let x = t.frame().x().as_vec().map(iv);
    let y = t.frame().y().as_vec().map(iv);
    let z = t.frame().z().as_vec().map(iv);
    let az = Sweep {
        p: x,
        q: y,
        base: x * iv(0.),
    };
    let d = az.at(u, Above);
    let sig = if u <= uv.mid().x { 1. } else { -1. };
    let ax = unit(z.cross(d))? * iv(sig);
    let (_, jump, speed) = az.slope(u.min(uv.x_min()), u.max(uv.x_max()), ax * iv(sig))?;
    let r = iv(t.minor().mm());
    let big = iv(t.major().mm());
    let reach = big + iv(2.) * r;
    if (big - iv(2.) * r).lo <= 0. || uv.y_min() < -2. || uv.y_max() > 2. {
        return None;
    }
    let leak = if sig > 0. {
        iv(u) - iv(uv.x_min())
    } else {
        iv(uv.x_max()) - iv(u)
    };
    let disp = iv(d.dot(ax).mag()) * reach + iv(z.dot(ax).mag()) * iv(2.) * r;
    let err = disp + (jump + iv(leak.hi.max(0.)) * speed) * reach * ax.norm();
    Some((center, ax, err))
}
fn chart(f: Face<'_>, edge: Use<'_>) -> Option<(f64, f64, I)> {
    let UseGeom::Pcurve {
        curve: Curve2::Nurbs(p),
        interval,
    } = edge.geom()
    else {
        return None;
    };
    if f.loops().len() != 1
        || !f.loops().next()?.record().is_outer(f.surface())?
        || p.domain() != *interval
        || p.weights().is_some()
        || !p.knot_vector().is_clamped()
        || p.degree() + 1 != p.points().len()
        || p.points().array_windows::<2>().any(|p| p[1][1] <= p[0][1])
    {
        return None;
    }
    let [s, h] = *p.points().first()?;
    if p.points().last()? != &[s, 1.] || h <= 0. || h >= 1. {
        return None;
    }
    let dir = if s < f.uv_whole()?.mid().x { 1. } else { -1. };
    let bounds = p.points().iter().map(|p| iv(p[0])).reduce(I::hull)?;
    let mut found = false;
    for v in f.uses() {
        if v.edge().id() == edge.edge().id() {
            continue;
        }
        if let Some([a, b]) = iso(v)
            && a == [s, 0.]
            && b == [s, h]
        {
            found = true;
            continue;
        }
        let UseGeom::Pcurve {
            curve: Curve2::Nurbs(q),
            interval,
        } = v.geom()
        else {
            return None;
        };
        if q.domain().min() > interval.min()
            || q.domain().max() < interval.max()
            || q.weights().is_some()
        {
            return None;
        }
        if q.points().iter().all(|p| p[1] == 0.) || q.points().iter().all(|p| p[1] == 1.) {
            continue;
        }
        if !q
            .points()
            .iter()
            .all(|p| ((iv(p[0]) - bounds) * iv(dir)).lo > 0.)
        {
            return None;
        }
    }
    found.then_some((s, h, bounds))
}
// Charge both trims and both nets to the same limited scan. Short
// grants retain the normal search. A miss cannot spend its reserve.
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
    if budget.remaining() < 2 * WORK || !limit.is_finite() || limit <= 0. {
        return None;
    }
    let mut share = Budget::new(WORK);
    let ok = trial(a, b, shared, limit, zone, &mut share, stop);
    budget.record(share.used().min(WORK));
    ok.filter(|_| share.used() <= WORK).map(|_| ())
}
fn trial(
    a: Face<'_>,
    b: Face<'_>,
    shared: &[scx_brep::EdgeId],
    limit: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let (w, f) = match (a.surface(), b.surface()) {
        (Surface::Torus(_), Surface::Nurbs(n)) if n.degree(U) == 7 && n.degree(V) == 2 => (a, b),
        (Surface::Nurbs(n), Surface::Torus(_)) if n.degree(U) == 7 && n.degree(V) == 2 => (b, a),
        _ => return None,
    };
    for face in [w, f] {
        super::trims_read(face.uses().map(Use::geom), &mut super::paid(budget, stop))?;
        if face.record().is_bounded_region() != Some(true)
            || face.uses().any(|u| super::super::seam(u.edge(), face))
        {
            return None;
        }
        if let Some(n) = face.surface().exact_net() {
            budget.charge(n.points().points().len() as u64).ok()?;
        }
    }

    budget.charge(96).ok()?;
    strip(w, f, shared.first().copied(), limit, zone, budget, stop)
}
fn strip(
    w: Face<'_>,
    f: Face<'_>,
    shared: Option<scx_brep::EdgeId>,
    limit: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let Surface::Torus(t) = w.surface() else {
        return None;
    };
    let g = f.surface().exact_net()?;
    let dom = g.domain();
    let b = f.uv_whole()?;
    if !std::ptr::eq(g, g.formula())
        || g.degree(U) != 7
        || g.degree(V) != 2
        || g.period(U).is_some()
        || g.period(V).is_some()
        || g.points().ncols() != 3
        || dom.intersect(b)? != b
        || !g.knot_vector(V).is_clamped()
        || !g.knot_vector(U).is_clamped()
        || dom.y_min() != 0.
        || dom.y_max() != 1.
    {
        return None;
    }
    let sharing = f.uses().find(|t| Some(t.edge().id()) == shared);
    if sharing.is_none() != shared.is_none() {
        return None;
    }
    let mut support = None;
    let ((s, h, bounds), u, corner) = if let Some(edge) = sharing {
        let mate = w.uses().find(|v| v.edge().id() == edge.edge().id())?;
        if edge.edge().fins().len() != 2 {
            return None;
        }
        let EdgeShape::Curve { interval: rail, .. } = edge.edge().shape() else {
            return None;
        };
        let UseGeom::Pcurve {
            curve: Curve2::Nurbs(p),
            interval,
        } = mate.geom()
        else {
            return None;
        };
        let UseGeom::Pcurve {
            interval: edge_t, ..
        } = edge.geom()
        else {
            return None;
        };
        if edge_t != rail {
            return None;
        }
        let u = (*p.points().first()?)[0];
        if p.points().iter().any(|q| q[1].abs() > 2.)
            || interval != rail
            || p.domain() != *interval
            || p.weights().is_some()
            || !p.knot_vector().is_clamped()
        {
            return None;
        }
        if !p.points().iter().all(|q| q[0] == u) {
            support = Some(mate);
        }
        (chart(f, edge)?, u, false)
    } else {
        use scx_num::vector2d::Point2;
        let uv = w.uv_whole()?;
        let mut pick = None;
        let mut best = f64::INFINITY;
        for u in [uv.x_min(), uv.x_max()] {
            for v in [uv.y_min(), uv.y_max()] {
                let q = w.surface().point(Point2::new(u, v));
                for s in [b.x_min(), b.x_max()] {
                    let d = (q - f.surface().point(Point2::new(s, 1.))).length();
                    if d < best {
                        best = d;
                        pick = Some((s, u));
                    }
                }
            }
        }
        let (s, u) = pick?;
        ((s, 1., iv(s)), u, true)
    };
    let (o, ax, err) = torus(w, u)?;
    let edge_gap = iv(limit) * iv(0.01);
    let tor_gap = iv(limit) * iv(0.19);
    let gt = g.weights()?;
    let gp = g.weighted_points()?;
    let len = gt.nrows();
    let knots = g.knots(U);
    if (len - 1) % 7 != 0 || !gt.points().iter().all(|&x| x > 0. && x.is_finite()) {
        return None;
    }
    let mut first = None;
    let mut cosine = 1f64;
    let rows = |i: usize| {
        super::controls::stencil(|j| {
            Some({
                let v = iv(*gt.get(i, j)?);
                H {
                    p: super::controls::relative(*gp.get(i, j)?, o, v),
                    w: v,
                }
            })
        })
    };
    let rev = s > b.mid().x;
    let z = t.frame().z().as_vec().map(iv);
    let r = iv(2.) * iv(t.minor().mm());
    let height = (r * z.dot(z)
        + iv(2.)
            * (iv(t.major().mm()) + r)
            * (iv(t.frame().x().as_vec().map(iv).dot(z).mag())
                + iv(t.frame().y().as_vec().map(iv).dot(z).mag())))
    .hi;

    for i in (0..len - 1).step_by(7) {
        budget.charge(1).ok()?;
        stop.check().ok()?;
        let l = *knots.get(i + 7)?;
        let r = *knots.get(i + 8)?;
        if !(l < r && r == (*knots.get(i + 14)?)) {
            return None;
        }
        if r < b.x_min() || l > b.x_max() {
            continue;
        }
        let mut part: [[H; 3]; 8] = super::controls::stencil(|k| rows(i + k))?;
        if l > s || r < s {
            let below = part
                .iter()
                .all(|row| negative(row.map(|p| p.p.dot(ax) + err * p.w)));
            if !below
                && part
                    .iter()
                    .flatten()
                    .map(|p| p.q().dot(z))
                    .reduce(I::hull)?
                    .mig()
                    <= height
            {
                return None;
            }
            continue;
        }
        if first.is_some() || l > bounds.lo || r < bounds.hi {
            return None;
        }
        let extent = part.iter().flatten().map(|p| p.q()).reduce(hull)?;
        if rev {
            part.reverse();
        }
        for a in part.windows(2) {
            for j in 0..3 {
                let d = *a.get(1)?.get(j)?;
                let s = *a.first()?.get(j)?;
                let dw = d.w - s.w;
                let v = d.p - s.p - extent * dw;
                let rate = -v.dot(ax) / v.norm();
                if !rate.is_finite() {
                    return None;
                }
                cosine = cosine.min(rate.lo);
            }
        }
        let t = if rev {
            (iv(r) - iv(s)) / (iv(r) - iv(l))
        } else {
            (iv(s) - iv(l)) / (iv(r) - iv(l))
        };
        for k in 1..8 {
            for h in 0..8 - k {
                for j in 0..3 {
                    *part.get_mut(h)?.get_mut(j)? =
                        (*part.get(h)?.get(j)?).at(*part.get(h + 1)?.get(j)?, t);
                }
            }
        }
        first = Some(part[0]);
    }
    let start = first?;
    if cosine <= 0. {
        return None;
    }
    // For an isolated contact the nearest boundary need not be the
    // vertex. If an entire transverse section is a certified trim,
    // use its point at the same V. On this span the axial derivative
    // bounds travel by projected travel / cosine. Positive weights
    // put the whole initial section inside the hull of its poles.
    // Charge any distance between the uv box and the real iso edge.
    if corner && cosine.is_finite() {
        let reach = start.iter().map(|p| p.q().dot(ax)).reduce(I::hull)?;
        let width = iv((reach + err).hi.max(0.)) / iv(cosine);
        if reach.is_finite() && width.is_finite() && width.hi < limit {
            let b_mid = b.mid().x;
            for leg in f.uses() {
                stop.check().ok()?;
                budget.charge(1).ok()?;
                // This certificate pays for one use, so require that one
                // use to cover the parameter curve and space curve alike.
                let UseGeom::Pcurve {
                    curve: Curve2::Nurbs(pc),
                    interval,
                } = leg.geom()
                else {
                    continue;
                };
                let EdgeShape::Curve {
                    interval: space, ..
                } = leg.edge().shape()
                else {
                    continue;
                };
                if pc.domain() != *interval || interval != space {
                    continue;
                }
                let Some([[t, a], [t1, b]]) = iso(leg) else {
                    continue;
                };
                if t != t1
                    || a.min(b) != 0.
                    || a.max(b) != 1.
                    || leg.edge().fins().filter(|v| v.face == f.id()).count() != 1
                {
                    continue;
                }
                if rev && t < b_mid || !rev && t > b_mid {
                    continue;
                }
                let dist = (iv(t) - iv(s)).mag();
                if !dist.is_finite() || t < dom.x_min() || t > dom.x_max() {
                    continue;
                }
                let pad = if s == t {
                    iv(0.)
                } else {
                    let rect =
                        scx_num::extent2d::Extent2d::from_bounds(s.min(t), 0., s.max(t), 1.)?;
                    let Some(j) = f.surface().jet1_over(rect) else {
                        continue;
                    };
                    iv(dist) * j.su.norm()
                };
                // The euclidean distance to this boundary is bounded by the
                // path to the box side, the padding and the edge gap.
                let result = width + pad;
                let room = (iv(limit) - result).lo * 0.5;
                if result.is_finite()
                    && room > 0.
                    && (result + iv(room)).hi <= limit
                    && crate::gaps::trim_within(leg, room, zone, budget, stop).ok()?
                {
                    return Some((result + iv(room)).hi);
                }
            }
        }
    }
    // The lower half is bounded by the fixed station. Its last column is
    // at the start of the shared edge and is treated as an endpoint.
    let q = clip(start, iv(h));
    let endpoint = q[2].q();
    let mut decay = iv(cosine);
    for z in [q[0], q[1]] {
        let v = z.q() - endpoint;
        let r = -v.dot(ax) / v.norm();
        if r.lo <= 0. || !r.is_finite() {
            return None;
        }
        decay = iv(decay.lo.min(r.lo));
    }
    let leak = if rev {
        iv(b.x_max()) - iv(s)
    } else {
        iv(s) - iv(b.x_min())
    };
    let extra = if leak.hi > 0. {
        let j = f
            .surface()
            .jet1_over(scx_num::extent2d::Extent2d::from_bounds(
                if rev { s } else { b.x_min() },
                0.,
                if rev { b.x_max() } else { s },
                1.,
            )?)?;
        iv(leak.hi) * j.su.norm()
    } else {
        iv(0.)
    };
    let outside = extra + iv((err + endpoint.dot(ax) + extra * ax.norm()).hi.max(0.)) / decay;
    if corner {
        let result = outside + super::azimuth::distance(f, o + endpoint)?;
        return (result.is_finite() && result.hi <= limit).then_some(result.hi);
    }
    let edge = sharing?;
    let mate = w.uses().find(|v| v.edge().id() == edge.edge().id())?;
    let inside = if let Some(mate) = support {
        let (tilt, loss) = slant(w, mate, ax, budget, stop)?;
        let rate = iv(cosine) - tilt;
        if rate.lo <= 0. {
            return None;
        }
        (loss + (edge_gap + tor_gap) * (ax.norm() + tilt)) / rate
    } else {
        (err * iv(2.) + (edge_gap + tor_gap) * ax.norm()) / iv(cosine)
    };
    let result = iv(outside.hi.max(inside.hi)) + edge_gap;

    if !result.is_finite() || result.hi > limit {
        return None;
    }
    for (u, m) in [(edge, edge_gap), (mate, tor_gap)] {
        if !crate::gaps::trim_within(u, m.lo, zone, budget, stop).ok()? {
            return None;
        }
    }
    Some(result.hi)
}

// For any point R on the shared torus trim and P on the trimmed
// torus, prove ax.(P-R) >= -tilt |P-R| - error. This replaces
// the constant-meridian argument only on a monotone end graph.
fn slant(w: Face<'_>, mate: Use<'_>, ax: X, budget: &mut Budget, stop: &Stop) -> Option<(I, I)> {
    use scx_curve::arcs::Arcs;
    let Surface::Torus(t) = w.surface() else {
        return None;
    };
    let UseGeom::Pcurve {
        curve: Curve2::Nurbs(p),
        interval,
    } = mate.geom()
    else {
        return None;
    };
    if w.loops().len() != 1
        || !w.loops().next()?.record().is_outer(w.surface())?
        || p.domain() != *interval
        || p.degree() + 1 != p.points().len()
        || p.weights().is_some()
        || !p.knot_vector().is_clamped()
    {
        return None;
    }
    let ps = p.points();
    let mut lo = *ps.first()?;
    let mut hi = *ps.last()?;
    let uv = w.uv_whole()?;
    let sig = if lo[0] <= uv.mid().x { 1. } else { -1. };
    if lo[1] > hi[1] {
        std::mem::swap(&mut lo, &mut hi);
    }
    if !hi[1].is_finite() || hi[1] <= lo[1] || !lo[1].is_finite() {
        return None;
    }
    let mut slope = 0f64;
    let dir = iv((ps.last()?[1] - ps.first()?[1]).signum());
    for a in ps.windows(2) {
        let dv = (iv((*a.get(1)?)[1]) - iv((*a.first()?)[1])) * dir;
        if dv.lo <= 0. {
            return None;
        }
        slope = slope.max(((iv((*a.get(1)?)[0]) - iv((*a.first()?)[0])) / dv).mag());
    }
    let slope = iv(slope);
    let ub = ps.iter().map(|q| iv(q[0])).reduce(I::hull)?;
    let mut leak = 0f64;
    // In a horizontal section the lowest oriented U is attained
    // on a boundary. Other boundaries must either be behind the
    // graph or confined to one of its ends, with the entire
    // possible overlap in V charged against the slope above.
    for leg in w.uses() {
        budget.charge(1).ok()?;
        stop.check().ok()?;
        if leg.edge().fins().filter(|v| v.face == w.id()).count() != 1 {
            return None;
        }
        if leg.edge().id() == mate.edge().id() {
            continue;
        }
        let UseGeom::Pcurve { curve, interval } = leg.geom() else {
            return None;
        };
        let q = curve.enclose_over(interval.min(), interval.max());
        if !q.x.is_finite() || !q.y.is_finite() {
            return None;
        }
        if ((q.x - ub) * iv(sig)).lo >= 0. {
            continue;
        }
        let below = (iv(lo[0]) - q.x) * iv(sig) + slope * iv((q.y - iv(lo[1])).hi.max(0.));
        let above = (iv(hi[0]) - q.x) * iv(sig) + slope * iv((iv(hi[1]) - q.y).hi.max(0.));
        if !below.is_finite() || !above.is_finite() {
            return None;
        }
        leak = leak.max(below.hi.min(above.hi));
    }
    // Move first along V at the trim's azimuth, then along U to
    // the query point. In either V direction choose a supporting
    // vector g within 'tilt' of ax. Positive projected motion in V
    // must pay for all possible opposite motion in U. Derivative
    // bounds are piecewise, so quadrant jumps are charged separately.
    let [x, y, z] = [t.frame().x(), t.frame().y(), t.frame().z()].map(|v| v.as_vec().map(iv));
    let az = Sweep {
        p: x,
        q: y,
        base: x * iv(0.),
    };
    let arc = Arcs::turn(1.);
    let side = arc.piece(ub.mid(), Above);
    if (ub.lo * 4.).floor() != (ub.hi * 4.).floor() {
        return None;
    }
    let (a, b) = arc.cos_sin(ub, side);
    let r = iv(t.minor().mm());
    let reach = iv(t.major().mm()) + iv(2.) * r;
    let m = Sweep {
        p: (x * a + y * b) * r,
        q: z * (iv(t.sense().sign()) * r),
        base: x * iv(0.),
    };
    let (l, h) = (uv.y_min().min(lo[1]), uv.y_max().max(hi[1]));
    let chord = unit(m.at(h, Above) - m.at(l, Above))?;
    let tilt = chord * iv(0.03125);
    let mut err = 0f64;
    for sign in [1., -1.] {
        let g = ax + tilt * iv(sign);
        let (_, ju, speed, _) =
            az.rates(uv.x_min().min(ub.lo), uv.x_max().max(ub.hi), g * iv(sig))?;
        let (_, jv, _, lower) = m.rates(l, h, g * iv(sign))?;
        let upper = speed * reach * g.norm();
        if !upper.is_finite()
            || !lower.lo.is_finite()
            || lower.lo <= (upper * slope).hi
            || !(upper * slope).hi.is_finite()
        {
            return None;
        }
        let error = (ju * reach + jv) * g.norm() + iv(leak) * upper;
        if !error.is_finite() {
            return None;
        }
        err = err.max(error.hi);
    }
    Some((tilt.norm(), iv(err)))
}

// A strictly negative quadratic on the nonnegative projective line.
// Equality at the double root or either pole is not separation.
fn negative([a, b, c]: [I; 3]) -> bool {
    [a, b, c].into_iter().all(I::is_finite)
        && a.hi < 0.
        && c.hi < 0.
        && (b.hi <= 0. || b.square().hi < (a * c).lo)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn a_double_root_at_the_middle_is_not_separation() {
        for scale in [0.125, 1., 16384.] {
            let test = |b| negative([iv(-scale), b, iv(-scale)]);
            assert!(test(iv(0.5 * scale)));
            assert!(test(iv(-2. * scale)));
            assert!(!test(iv(scale)));
            assert!(!test(iv(2. * scale)));
            assert!(!test(I::new(-scale, scale)));
            assert!(!negative([iv(0.), iv(-scale), iv(-scale)]));
        }
    }
}
