// Written for solidcorex. Apache-2.0.
//! Sufficient certificate for a smooth joint between rational Bezier strips.
pub(super) mod subdivision;
use scx_num::interval::Ivl;
use scx_nurbs_surface::{KnotLine, NurbsSurface, ParamAxis};

// Subtract the weighted origin before rounding to an interval.
// Separately rounding the product costs ulps of the world position
// rather than of the local control polygon.
pub(super) fn centred(p: f64, origin: f64, weight: f64) -> Ivl {
    let v = scx_num::eft::fma(-origin, weight, p);
    Ivl::outward_ulp(v, v)
}

// The old cut is an interior knot of two consecutive periods.
// The doubled net is only a witness, never the output surface.
pub(super) fn across(n: &NurbsSurface<3>, axis: ParamAxis, zone: f64) -> bool {
    if !n.closes_smoothly(axis) {
        return false;
    }
    let Some(copies) = n.repeated(axis, 0..=1) else {
        return false;
    };
    let (_, hi) = n.knot_vector(axis).ends();
    let Some((_, times)) = copies
        .surface
        .knot_vector(axis)
        .interior_breakpoints()
        .find(|&(t, _)| t == hi)
    else {
        return false;
    };
    copies.gap <= zone / 16.
        && continues(
            &copies.surface,
            axis,
            KnotLine {
                own: hi,
                at: hi,
                times,
            },
            zone,
        )
}

// Local B-spline windows contain a single span or a pair. Adjacent spans
// meet at the same endpoint by basis continuity, so keep it only once.
// Nothing is inserted into the surface, even on a successful proof.
pub(super) fn blossom(knots: &[f64], d: usize, poles: &[[Ivl; 4]]) -> Option<Vec<[Ivl; 4]>> {
    // Knots are extracted by convex combinations. In particular a
    // constant weight stays exact even if the arithmetic bound widens.
    let mut hull = *poles.first()?;
    for p in poles {
        for (x, &v) in hull.iter_mut().zip(p) {
            *x = x.hull(v);
        }
    }
    let bounded: Vec<_> = poles
        .iter()
        .map(|p| {
            let mid = p.map(Ivl::mid);
            let mut err = [0.; 4];
            for ((e, &x), y) in err.iter_mut().zip(p).zip(mid) {
                *e = x.sub_ulp(Ivl::from(y)).mag();
            }
            (mid, err)
        })
        .collect();
    let spans = scx_nurbs_surface::bezier::spans(knots, d, &bounded);
    let n = if poles.len() == d + 1 { 1 } else { 2 };
    if spans.len() != n || spans.iter().any(|(_, _, row)| row.len() != d + 1) {
        return None;
    }
    spans
        .iter()
        .enumerate()
        .flat_map(|(i, (_, _, row))| row.iter().skip(i))
        .map(|(h, r)| {
            let mut out = [Ivl::from(0.); 4];
            for (((x, &v), &e), bound) in out.iter_mut().zip(h).zip(r).zip(hull) {
                if !(e >= 0. && e.is_finite() && v.is_finite()) {
                    return None;
                }
                *x = Ivl::from(v).add_ulp(Ivl::new(-e, e)).meet(bound)?;
            }
            Some(out)
        })
        .collect()
}

// The left strip runs from -1 to 0, the right from 0 to 1. Continue
// the left homogeneous polynomial with x = l*y/(1+(a-l-1)*y).
// Positive l and a-l keep the map increasing and free of poles.
// In Bernstein form the new controls are the last entries of de
// Casteljau's triangle with each step a*next - l*prev. Requiring
// the SAME map on every row proves continuation also between rows,
// including a collapsed row at a pole. No normal sampling or fitting.
pub(super) fn continues(n: &NurbsSurface<3>, axis: ParamAxis, k: KnotLine, zone: f64) -> bool {
    check(n, axis, k, zone, None)
}

// The local net is certified independently, with the same knot
// vectors and weights. Estimate the projective map in its frame so
// rounding in a short world-space tangent cannot distort the weight
// prediction. The actual controls still have to meet the geometric
// and denominator bounds for that same map.
pub(super) fn check(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    k: KnotLine,
    zone: f64,
    reference: Option<&super::overlap::Witness>,
) -> bool {
    if !std::ptr::eq(n, n.formula()) {
        return false;
    }
    let (lo, hi) = n.knot_vector(axis).ends();
    if k.own == lo || k.own == hi {
        // An open end touched by a transverse trim has no second
        // interval. A periodic joint has to pass the same proof as
        // an interior knot. The topology walker keeps a closing seam.
        return n.period(axis).is_none() || across(n, axis, zone);
    }
    let d = n.degree(axis);
    let t = n.knots(axis);
    let i = t.partition_point(|&x| x < k.own);
    if d < 2 || k.times == 0 || k.times > d || i <= d || i + k.times + d >= t.len() {
        return false;
    }
    let mid = i - 1;
    let last = mid + k.times;
    let independent =
        k.times == d && t.get(i - d) == t.get(mid) && t.get(i + d) == t.get(i + 2 * d - 1);
    let rows = match axis {
        ParamAxis::U => n.points().ncols(),
        ParamAxis::V => n.points().nrows(),
    };
    let get = |n: &NurbsSurface<3>, row, col| {
        let (u, v) = match axis {
            ParamAxis::U => (col, row),
            ParamAxis::V => (row, col),
        };
        let p = *n.points().get(u, v)?;
        let w = match n.weights() {
            Some(w) => *w.get(u, v)?,
            None => 1.,
        };
        (w > 0.).then_some((p, w))
    };
    // Estimate a candidate from the largest tangent component. Its
    // accuracy is immaterial to acceptance: check all coefficients.
    let proposal = reference.map_or(n, super::overlap::Witness::net);
    let mut best = 0.;
    let (mut l, mut a) = (0., 0.);
    let mut weight = f64::INFINITY;
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    for row in 0..rows {
        if k.times == d {
            let (Some((p, w)), Some((q, v)), Some((r, z))) = (
                get(proposal, row, mid - 1),
                get(proposal, row, mid),
                get(proposal, row, mid + 1),
            ) else {
                return false;
            };
            for ((p, q), r) in p.into_iter().zip(q).zip(r) {
                let b = w * (q - p);
                if b.abs() > best {
                    best = b.abs();
                    l = z * (r - q) / b;
                    a = (z + l * w) / v;
                }
            }
        }
        for col in mid - d..=last {
            let Some((point, w)) = get(n, row, col) else {
                return false;
            };
            weight = weight.min(w);
            for ((x, y), p) in min.iter_mut().zip(&mut max).zip(point) {
                *x = x.min(p);
                *y = y.max(p);
            }
        }
    }
    if k.times != d {
        // Coupled B-splines are already in one parameter chart. Continue
        // in that chart, accounting for the widths of its adjacent spans.
        let (Some(&x), Some(&y)) = (t.get(mid), t.get(last + 1)) else {
            return false;
        };
        l = (y - k.own) / (k.own - x);
        a = 1. + l;
    }
    if !(l > 0. && a > l && a.is_finite()) {
        return false;
    }
    let span = max
        .into_iter()
        .zip(min)
        .map(|(x, y)| (Ivl::from(x) - Ivl::from(y)).mag())
        .fold(0., f64::max);
    if !(span > 0. && span.is_finite()) {
        return false;
    }
    // Prefer continuing the longer strip into the shorter one. For
    // nearly equal lengths that ordering can flip on a rounding error.
    // Either direction proves the same joint, but extrapolates a
    // different set of stored controls. Require one direction to
    // certify the entire net, never cherry-pick by row or coefficient.
    let mut strip = Vec::with_capacity(d + 1);
    // The evaluator reads stored wP. Its full geometric bound is mandatory.
    // When wP is exactly the rounded product of the recorded P and w,
    // a second algebraic witness is available: multiply *after* centring.
    // Never use a recovered or fitted pole in place of that identity.
    let controls = |row: usize, factored: bool| {
        let point = move |col| {
            let (p, w) = get(n, row, col)?;
            let mut h = [Ivl::from(w); 4];
            let (i, j) = match axis {
                ParamAxis::U => (col, row),
                ParamAxis::V => (row, col),
            };
            let weighted = match n.weighted_points() {
                Some(net) => *net.get(i, j)?,
                None => p,
            };
            for (((h, x), y), pole) in h.iter_mut().zip(weighted).zip(min).zip(p) {
                *h = if factored {
                    if (pole * w).to_bits() != x.to_bits() {
                        return None;
                    }
                    Ivl::difference(pole, y).mul_ulp(Ivl::from(w))
                } else {
                    centred(x, y, w)
                };
            }
            Some(h)
        };
        let extracted = if independent {
            None
        } else {
            // Only the two active knot spans. Include the outward
            // rounding error of every blossom in the existing proof.
            let knots = t.get(mid - d..=last + d + 1)?;
            let poles = (mid - d..=last).map(point).collect::<Option<Vec<_>>>()?;
            Some(if k.times == d {
                subdivision::adjacent(knots, d, &poles)?
            } else {
                blossom(knots, d, &poles)?
            })
        };
        Some((point, extracted))
    };
    let mut check = |reverse: bool, factored: bool| -> Option<bool> {
        let (a, l) = if reverse { (a / l, 1. / l) } else { (a, l) };
        if !(l > 0. && a > l && a.is_finite()) {
            return None;
        }
        let (a, l) = (Ivl::from(a), Ivl::from(l));
        let mut dp: f64 = 0.;
        let mut dw: f64 = 0.;
        for row in 0..rows {
            let (point, extracted) = controls(row, factored)?;
            let control = |col| {
                let col = if reverse { 2 * mid - col } else { col };
                match &extracted {
                    Some(v) => v.get(col - (mid - d)).copied(),
                    None => point(col),
                }
            };
            strip.clear();
            for col in mid - d..=mid {
                let h = control(col)?;
                strip.push(h);
            }
            for j in 1..=d {
                let mut next = strip.pop()?;
                for item in strip.iter_mut().rev() {
                    let prior = *item;
                    for (v, w) in item.iter_mut().zip(next) {
                        *v = a.mul_ulp(w).sub_ulp(l.mul_ulp(*v));
                    }
                    next = prior;
                }
                let continued = strip.last()?;
                let h = control(mid + j)?;
                for (c, (y, x)) in continued.iter().zip(h).enumerate() {
                    let e = (*y - x).mag();
                    if !e.is_finite() {
                        return None;
                    }
                    if c == 3 {
                        dw = dw.max(e);
                    } else {
                        dp = dp.max(e);
                    }
                }
            }
        }
        // Bernstein coefficients bound the entire strip. Divide by the
        // smaller weight, accounting for denominator error in each axis.
        let round = 64. * f64::EPSILON;
        let err = Ivl::from(dp) + Ivl::from(span) * Ivl::from(dw);
        (dw <= round * weight
            && (err * Ivl::from(2.)).hi
                < (Ivl::from(zone / 16.) * (Ivl::from(weight) - Ivl::from(dw))).lo)
            .then_some(dp <= round * weight * span)
    };
    if [l > 1., l <= 1.]
        .into_iter()
        .any(|reverse| match check(reverse, false) {
            Some(true) => true,
            Some(false) if reference.is_some() => true,
            Some(false) if n.is_rational() => check(reverse, true) == Some(true),
            _ => false,
        })
    {
        return true;
    }
    // For high degrees outward errors may grow exponentially during
    // extrapolation even on an exactly subdivided pair. Use the same
    // coefficient and physical limits on a forward construction.
    if reference.is_some() || k.times != d {
        return false;
    }
    let verify = || -> Option<()> {
        let mut lines = Vec::with_capacity(rows);
        for row in 0..rows {
            let (point, extracted) = controls(row, false)?;
            lines.push(match extracted {
                Some(points) => points,
                None => (mid - d..=last).map(point).collect::<Option<Vec<_>>>()?,
            });
        }
        let (&start, &end) = (t.get(mid)?, t.get(last + 1)?);
        let width = (k.own - start) / (end - start);
        [width, 1. / (1. + l)]
            .into_iter()
            .find_map(|f| subdivision::proves(&lines, d, f, weight, span, zone))
    };
    verify().is_some()
}

// A pair of independently stored, abutting nets need not share an
// open parameter box. Join only at an existing common domain end,
// with no parameter shift and zero certified movement of either piece.
// A positional join alone says nothing about the removed edge: the
// resulting knot still has to pass the same smoothness test as a cut
// of one net. The original trims stay exactly where they were.
pub(super) fn span(x: &super::Surface, y: &super::Surface, zone: f64) -> Option<super::Surface> {
    use ParamAxis::{U, V};
    let (super::Surface::Nurbs(a), super::Surface::Nurbs(b)) = (x, y) else {
        return None;
    };
    for axis in [U, V] {
        let other = axis.opposite();
        if a.knot_vector(other) != b.knot_vector(other)
            || a.period(other) != b.period(other)
            || a.period(axis).is_some()
            || b.period(axis).is_some()
            || !a.knot_vector(axis).is_clamped()
            || !b.knot_vector(axis).is_clamped()
            || a.degree(axis) != b.degree(axis)
        {
            continue;
        }
        let (p, q) = a.knot_vector(axis).ends();
        let (r, s) = b.knot_vector(axis).ends();
        let (left, right, at) = if q == r {
            (a, b, q)
        } else if s == p {
            (b, a, s)
        } else {
            continue;
        };
        let n = left.joined(right, axis, 0.).ok()?.surface;
        if n.period(other) != a.period(other) || n.period(axis).is_some() {
            return None;
        }
        // Joining may average the shared row or remove a knot. Accept
        // only a literal concatenation of the stored polynomials: no
        // reliance on rounded Euclidean controls or deviation estimates.
        let d = n.degree(axis);
        let mut knots = left.knots(axis).to_vec();
        knots.pop()?;
        knots.extend(right.knots(axis).iter().skip(d + 1));
        if knots != n.knots(axis)
            || !copied(left, &n, axis, 0)
            || !copied(right, &n, axis, left.knot_vector(axis).point_count() - 1)
        {
            return None;
        }
        if continues(
            &n,
            axis,
            KnotLine {
                own: at,
                at,
                times: d,
            },
            zone,
        ) {
            return Some(super::Surface::Nurbs(n.into()));
        }
    }
    None
}

fn copied(piece: &NurbsSurface<3>, n: &NurbsSurface<3>, axis: ParamAxis, offset: usize) -> bool {
    if !std::ptr::eq(piece, piece.formula())
        || n.knot_vector(axis.opposite()) != piece.knot_vector(axis.opposite())
        || piece.degree(axis) != n.degree(axis)
        || piece.is_rational() != n.is_rational()
    {
        return false;
    }
    let controls = piece.weighted_points().unwrap_or_else(|| piece.points());
    let joined = n.weighted_points().unwrap_or_else(|| n.points());
    controls.rows().enumerate().all(|(i, row)| {
        row.iter().enumerate().all(|(j, h)| {
            let (u, v) = match axis {
                ParamAxis::U => (i + offset, j),
                ParamAxis::V => (i, j + offset),
            };
            joined.get(u, v) == Some(h)
                && piece.weights().and_then(|w| w.get(i, j))
                    == n.weights().and_then(|w| w.get(u, v))
        })
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    #[test]
    #[allow(clippy::unwrap_used)]
    fn polynomial_and_rational_strips_require_one_continuation_across_all_rows() {
        let u = KnotVector::new(2, vec![-1., -1., -1., 0., 0., 1., 1., 1.]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let joint = KnotLine {
            own: 0.,
            at: 0.,
            times: 2,
        };
        for rational in [false, true] {
            for step in [0., 1e-10] {
                let mut pts = Vec::new();
                let mut weights = Vec::new();
                for (x, z) in [(-1., 1.), (-0.5, 0.), (0., 0.), (0.5, 0.), (1., 1.)] {
                    pts.push([x, 0., z]);
                    pts.push([x, 1., if x == 1. { z + step } else { z }]);
                    weights.extend([1., 2.]);
                }
                let n = NurbsSurface::new(
                    u.clone(),
                    v.clone(),
                    Net::new(5, 2, pts).unwrap(),
                    rational.then(|| Net::new(5, 2, weights).unwrap()),
                )
                .unwrap();
                for (s, axis) in [(&n, ParamAxis::U), (&n.swapped(), ParamAxis::V)] {
                    assert_eq!(continues(s, axis, joint, 1e-6), step == 0.);
                }
            }
        }
    }

    #[test]
    #[allow(clippy::unwrap_used)]
    fn coupled_spans_keep_real_curvature_breaks() {
        // A single knot of a quadratic guarantees C1 alone. A displacement
        // of a control outside the left span changes only the second
        // derivative at the joint. The tangent and both endpoints stay put
        // at the joint, but it can no longer be dissolved.
        let u = KnotVector::new(2, vec![-2., -2., -2., -1., 0., 1., 2., 2., 2.]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let joint = KnotLine {
            own: 0.,
            at: 0.,
            times: 1,
        };
        for world in [0., 1e6] {
            for step in [0., 1e-8] {
                let mut pts = Vec::new();
                let mut weights = Vec::new();
                // Blossom of (t,t*t) on consecutive pairs of knots.
                for (a, b) in [
                    (-2., -2.),
                    (-2., -1.),
                    (-1., 0.),
                    (0., 1.),
                    (1., 2.),
                    (2., 2.),
                ] {
                    for (y, w) in [(0., 1.), (1., 0.8)] {
                        let shift = if a == 1. && y == 1. { step } else { 0. };
                        pts.push([world + (a + b) * 0.5, -world + y, world + a * b + shift]);
                        weights.push(w);
                    }
                }
                let n = NurbsSurface::new(
                    u.clone(),
                    v.clone(),
                    Net::new(6, 2, pts).unwrap(),
                    Some(Net::new(6, 2, weights).unwrap()),
                )
                .unwrap();
                for (s, axis) in [(&n, ParamAxis::U), (&n.swapped(), ParamAxis::V)] {
                    assert_eq!(continues(s, axis, joint, 1e-5), step == 0.);
                }
            }
        }
    }
}
