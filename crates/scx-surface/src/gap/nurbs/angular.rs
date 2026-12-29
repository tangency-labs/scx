// Written for solidcorex. Apache-2.0.
//! A quarter-arc coordinate on a rational quadratic row. In the half-angle
//! variable both the spatial conic and the surface row are rational
//! quadratics. Bound their difference *before* taking the hull so the
//! large common part cancels, including on an obliquely cut extrusion.
use super::{Approach, Curve, Curve2, Ivl, NurbsSurface, ParamAxis, basis_at, homed, norm};
use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};
use scx_curve::AngleAxis;
use scx_num::trig::Trig;

fn combine(a: [Ivl; 3], x: Ivl, b: [Ivl; 3], y: Ivl) -> [Ivl; 3] {
    let [d, e, f] = b;
    let [a, b, c] = a;
    [a * x + d * y, b * x + e * y, c * x + f * y]
}

type H = ([Ivl; 3], Ivl);

/// Cross multiply in Bernstein form. A quotient with positive denominator
/// coefficients is a convex combination of the coefficient ratios. The
/// common binomial factor of degree four cancels in each such ratio.
fn difference(net: [H; 3], edge: [H; 3]) -> Option<f64> {
    let v = Ivl::from;
    let mut terms = [([v(0.); 3], v(0.)); 5];
    for (i, (p, w)) in net.into_iter().enumerate() {
        for (j, (q, d)) in edge.into_iter().enumerate() {
            let (num, den) = terms.get_mut(i + j)?;
            let factor = v(if i == 1 { 2. } else { 1. }) * v(if j == 1 { 2. } else { 1. });
            for ((a, x), y) in num.iter_mut().zip(p).zip(q) {
                *a = *a + (x * d - y * w) * factor;
            }
            *den = *den + w * d * factor;
        }
    }
    let mut gap = 0_f64;
    for (p, w) in terms {
        if !w.is_positive() || !w.is_finite() || !p.iter().all(|x| x.is_finite()) {
            return None;
        }
        gap = gap.max((norm(p) / w).hi);
    }
    gap.is_finite().then_some(gap)
}

pub(in crate::gap) fn bound(
    n: &NurbsSurface<3>,
    pc: &Curve2,
    curve: &Curve,
    (lo, hi): (f64, f64),
) -> Option<f64> {
    let Curve2::AngleLine(l) = pc else {
        return None;
    };
    let arcs = l.arcs();
    if !arcs.is_turn() || l.rate() != 0. {
        return None;
    }
    let [o, a, b] = super::super::conic_parts(curve)?;
    let (along, fixed) = match l.axis() {
        AngleAxis::U => (ParamAxis::U, ParamAxis::V),
        AngleAxis::V => (ParamAxis::V, ParamAxis::U),
    };
    let kv = n.knot_vector(along);
    let other = n.knot_vector(fixed);
    let (min, max) = other.ends();
    if other.degree() != 1
        || other.knots().len() != 4
        || kv.degree() != 2
        || kv.knots().len() != 12
        || l.other() < min
        || l.other() > max
    {
        return None;
    }
    let (first, basis) = basis_at(other, l.other())?;
    let first = first.checked_sub(other.degree())?;
    let weights = n.weights()?;
    let points = n.weighted_points()?;
    let v = Ivl::from;
    let row = |i| {
        let mut p = [v(0.); 3];
        let mut w = v(0.);
        for (j, &h) in basis.iter().enumerate() {
            let (r, c) = match along {
                ParamAxis::U => (i, first + j),
                ParamAxis::V => (first + j, i),
            };
            let q = points.get(r, c)?;
            let d = v(*weights.get(r, c)?);
            for ((x, y), z) in p.iter_mut().zip(q).zip(o) {
                *x = *x + h * (v(*y) - d * z);
            }
            w = w + h * d;
        }
        Some((p, w))
    };
    let sense = v(l.sense().sign());
    let phi = v(l.start()) + sense * Ivl::new(lo, hi);
    if !phi.is_finite() || phi.lo < -4. * FRAC_PI_2 || phi.hi > 8. * FRAC_PI_2 {
        return None;
    }
    let mut best = None;
    // Include both pieces at a break. Directed rounding also covers the
    // last ulp on either side of the division used to select the quarter.
    let quarters = phi / v(FRAC_PI_2);
    for k in -5..=8 {
        let k = f64::from(k);
        if quarters.hi < k || quarters.lo > k + 1. {
            continue;
        }
        let middle = k * FRAC_PI_2 + FRAC_PI_4;
        // u = m + scale * tan((phi - middle)/2). At the middle
        // du/dphi = scale/2. Read both directly from the arc map.
        let (m, [d]) = arcs.parameter_jet::<Ivl, 1>(v(middle), Approach::Above);
        let scale = v(2.) * d;
        if !scale.is_positive() {
            return None;
        }
        let (sin, cos) = ((v(middle) - v(l.start())) * sense).sin_cos();
        let x = combine(a, cos, b, sin);
        let y = combine(b, sense * cos, a, -sense * sin);
        // The coordinate increases on the entire quarter. Enclose its ends
        // with the same formula also for the slivers across a knot or seam.
        let q = Ivl::new(quarters.lo.max(k), quarters.hi.min(k + 1.)) * v(FRAC_PI_2) - v(middle);
        let end = |t| {
            let (s, c) = v(t).sin_cos();
            m + scale * (s / (v(1.) + c))
        };
        let range = end(q.lo).hull(end(q.hi));
        let (pieces, _) = homed(n, along, range)?;
        for (shift, span, i) in pieces {
            let knots = kv.knots();
            let left = *knots.get(i)?;
            let right = *knots.get(i + 1)?;
            if *knots.get(i.checked_sub(1)?)? != left
                || *knots.get(i + 2)? != right
                || left >= right
            {
                return None;
            }
            // A midpoint rounded onto a neighbouring span must not select its
            // polynomial on this piece. Only the two end spans can extrapolate.
            if (span.lo < left && i != 2) || (span.hi > right && i + 4 != knots.len()) {
                return None;
            }
            let controls = [row(i.checked_sub(2)?)?, row(i - 1)?, row(i)?];
            // Polar forms at (a,a), (a,b), (b,b) give the three control
            // points on any subinterval, including a continued end span.
            let pairs = [(span.lo, span.lo), (span.lo, span.hi), (span.hi, span.hi)];
            let coeff = |u| (v(u) - v(left)) / (v(right) - v(left));
            let net = pairs.map(|(u, t)| {
                let (p, r) = (coeff(u), coeff(t));
                let mut point = [v(0.); 3];
                let mut w = v(0.);
                for ((xyz, d), h) in controls.into_iter().zip([
                    (v(1.) - p) * (v(1.) - r),
                    p * (v(1.) - r) + r * (v(1.) - p),
                    p * r,
                ]) {
                    for (f, z) in point.iter_mut().zip(xyz) {
                        *f = *f + h * z;
                    }
                    w = w + d * h;
                }
                (point, w)
            });
            let tau = |u| (v(u) + shift - m) / scale;
            let edge = pairs.map(|(u, t)| {
                let (p, r) = (tau(u), tau(t));
                (combine(x, v(1.) - p * r, y, p + r), v(1.) + p * r)
            });
            best = Some(best.unwrap_or(0_f64).max(difference(net, edge)?));
        }
    }
    best
}
