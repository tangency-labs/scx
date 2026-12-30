// Written for solidcorex. Apache-2.0.
//! Find a separating half-space containing the wall. Distance to a
//! bounded straight edge is convex, hence distance minus any affine
//! function is convex. Certify the desired inequality on the poles of
//! the rational patch with a nonnegative multiple of the separator.
//! On the wall that linear term is nonpositive.
use super::flatt::lifted;
use super::lathe::unit;
use super::winrail::{X, iv, vec};
use scx_brep::Face;
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
};
use scx_nurbs_surface::ParamAxis::{U, V};
pub(crate) fn prove(
    w: Face<'_>,
    f: Face<'_>,
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let m = w.surface().exact_net()?;
    let dom = m.domain();
    let b = w.uv_whole()?;
    if !std::ptr::eq(m, m.formula())
        || m.degree(U) != 1
        || m.degree(V) != 3
        || m.period(U).is_some()
        || m.period(V).is_some()
        || m.points().nrows() != 2
        || m.weights().is_some()
        || !m.knot_vector(V).is_clamped()
        || !m.knot_vector(U).is_clamped()
    {
        return None;
    }
    let o = vec(*f.surface().exact_net()?.points().get(0, 2)?);
    let net = lifted(f, o)?.0;
    let [q, r, _] = (*net.first()?).map(super::flatt::H::q); // The tilt only proposes a candidate separator. Its magnitude is
    // independent of the tolerance and does not enter the acceptance test.
    let normal = unit(q - r)?;
    let axis = normal + unit(r)? * iv(0.01);
    let h = (I::new(b.x_min(), b.x_max()) - iv(dom.x_min())) / (iv(dom.x_max()) - iv(dom.x_min()));
    let mut peak = f64::NEG_INFINITY;
    let mut level = f64::NEG_INFINITY;
    let mut add = |a: X, b: X| {
        for (dir, max) in [(axis, &mut peak), (normal, &mut level)] {
            let v = (a - o).dot(dir) + (b - a).dot(dir) * h;
            *max = max.max(if v.is_finite() { v.hi } else { f64::INFINITY });
        }
    };
    budget.charge(m.points().ncols() as u64).ok()?;
    stop.check().ok()?;
    for (&a, &b) in m.points().row(0)?.iter().zip(m.points().row(1)?) {
        add(vec(a), vec(b));
    }
    for (a, b) in [(b.y_min(), dom.y_min()), (dom.y_max(), b.y_max())] {
        if a >= b {
            continue;
        }
        let row = |i| super::wintrim::piece::<4>(m.knots(V), m.points().row(i)?, a, b);
        for (a, b) in row(0)?.into_iter().zip(row(1)?) {
            add(a, b);
        }
    }
    if !peak.is_finite() {
        return None;
    }
    let tip = net.last()?[2].q();
    let mut vertices = Vec::new();
    for row in &net {
        for p in row {
            if !p.w.lo.is_finite() || p.w.lo <= 0. {
                return None;
            }
            let q = p.q();
            let projection = q.dot(axis);
            let slope = projection - iv(peak);
            if !slope.is_finite() {
                return None;
            }
            vertices.push((q, slope.lo, projection.lo, 0.));
        }
    }
    let center = super::lathe::distance(f, o)?;
    let mut best = f64::NEG_INFINITY;
    let mut candidates = vec![(vec([0.; 3]), vec([0.; 3]), center)];
    if let Some(err) = super::lathe::distance(f, o + tip) {
        candidates.push((tip, tip, err));
    }
    for e in f.uses() {
        let scx_brep::EdgeShape::Curve {
            curve: curve @ scx_curve::Curve::Line(_),
            interval,
        } = e.edge().shape()
        else {
            continue;
        };
        let [a, b] =
            [interval.min(), interval.max()].map(|t| curve.enclose_over(t, t).to_vec() - o);
        candidates.push((a, b, iv(0.)));
    }
    for (a, b, extra) in candidates {
        budget.charge(vertices.len() as u64).ok()?;
        stop.check().ok()?;
        let d = b - a;
        let n = d.norm_squared();
        let mut grad = 0f64;
        let mut lower = vec![];
        for &mut (q, s, _, ref mut distance) in &mut vertices {
            let t = if n.lo <= 0. {
                0.
            } else {
                ((q - a).dot(d) / n).lo.clamp(0., 1.)
            };
            let dist = ((q - a) - d * iv(t)).norm() + extra;
            if !dist.is_finite() {
                return None;
            }
            *distance = dist.hi;
            if s > 0. {
                grad = grad.max(((dist - iv(limit)) / iv(s)).hi);
            } else {
                lower.push((dist.hi, s));
            }
        }
        if !grad.is_finite() {
            continue;
        }
        let hi = lower
            .iter()
            .map(|&(d, s)| (iv(d) - iv(grad) * iv(s)).hi)
            .fold(0., f64::max);
        if hi <= limit {
            return Some(limit);
        }
        if grad > 0. {
            // Rearrange the same inequality into a sufficient upper
            // bound on the wall's projection. Each candidate has its
            // own fixed edge, gradient and threshold. A single one must
            // cover *all* poles, so take the minimum before the maximum.
            let cap = vertices
                .iter()
                .map(|&(_, _, proj, d)| (iv(proj) + (iv(limit) - iv(d)) / iv(grad)).lo)
                .fold(f64::INFINITY, f64::min);
            if cap.is_finite() {
                best = best.max(cap);
            }
        }
    }
    if best.is_finite() && tight::prove(w, o, axis, best, budget, stop).is_some() {
        return Some(limit);
    }
    // A tangent cap may leave the separating plane quadratically.
    // Bound the ratio t = (1-v)/v by solving the quadratic
    // lower bound on the homogeneous distance. Using t then bounds
    // the actual Euclidean distance to a known boundary point.
    if !level.is_finite() {
        return None;
    }
    let mut base = f64::INFINITY;
    let mut linear = 0f64;
    let mut debt = 0f64;
    let mut width = [0f64; 3];
    let mut scale = f64::INFINITY;
    for row in net {
        for (j, h) in row.iter().enumerate() {
            let v = h.p.dot(normal) - iv(level) * h.w;
            if !v.is_finite() || !h.w.is_finite() {
                return None;
            }
            match j {
                0 => base = base.min(v.lo),
                1 => linear = linear.max(-v.lo),
                _ => {
                    debt = debt.max(-v.lo);
                    scale = scale.min(h.w.lo);
                }
            }
            *width.get_mut(j)? = (*width.get(j)?).max(h.p.norm().hi);
        }
    }
    if !(base > 0. && scale > 0.) {
        return None;
    }
    let q = iv(linear) / iv(base);
    let t = q + (q.square() + iv(debt) / iv(base)).sqrt();
    let dist =
        (t.square() * iv(width[0]) + iv(2.) * t * iv(width[1]) + iv(width[2])) / iv(scale) + center;
    (dist.is_finite() && dist.hi <= limit).then_some(dist.hi)
}

#[path = "lip/tight.rs"]
mod tight;
