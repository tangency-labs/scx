// Written for solidcorex. Apache-2.0.
//! Contact of a rational quadratic ribbon and a cylinder. The projective
//! section parameter t=v/(1-v) gives a quartic for the squared radial
//! residual. Strictly signed coefficients after a nonnegative translation
//! t=delta+y leave all potential contacts inside a known chordal strip.
use super::controls::{X, iv, vec};
use scx_brep::{EdgeShape, Face};
use scx_curve::Curve;
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
};
use scx_nurbs_surface::ParamAxis::{U, V};
use scx_surface::Surface;
// Use the same capped scan for every grant. The calculation
// uses the stored homogeneous products, as the NURBS formula does.
const WORK: u64 = 1 << 14;
pub(in crate::cross) fn prove(
    a: Face<'_>,
    b: Face<'_>,
    ids: &[scx_brep::EdgeId],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    if !allowed.is_finite() || allowed <= 0. {
        return None;
    }
    let mut share = Budget::new(budget.remaining().min(WORK));
    let ok = separate(a, b, ids, allowed, &mut share, stop);
    budget.record(share.used().min(WORK));
    ok.filter(|()| share.used() <= share.limit())
}
fn separate(
    a: Face<'_>,
    b: Face<'_>,
    ids: &[scx_brep::EdgeId],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let (w, f, n) = match (a.surface(), b.surface()) {
        (Surface::Cylinder(_), Surface::Nurbs(n)) => (a, b, n),
        (Surface::Nurbs(n), Surface::Cylinder(_)) => (b, a, n),
        _ => return None,
    };
    if n.degree(V) != 2 || n.points().ncols() != 3 || n.weights().is_none() {
        return None;
    }
    // The proof uses the entire infinite cylinder. Only the spline trim
    // is read. No condition on the trimmed cylinder is needed.
    {
        let face = f;
        super::trims_read(
            face.uses().map(scx_brep::Use::geom),
            &mut super::paid(budget, stop),
        )?;
        if face.record().is_bounded_region() != Some(true) {
            return None;
        }
    }

    budget.charge(n.points().points().len() as u64).ok()?;
    match ids {
        [] => disjoint(w, f, budget, stop),
        &[id] => {
            let edge = f.uses().find(|u| u.edge().id() == id)?.edge();
            if super::super::seam(edge, f) || super::super::seam(edge, w) {
                return None;
            }
            shared(w, f, allowed, budget, stop, id).map(|_| ())
        }
        _ => None,
    }
}
fn hull(a: X, b: X) -> X {
    scx_num::vector3d::Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}
fn choose(n: usize, k: usize) -> f64 {
    // All binomial coefficients through degree 22 are exact in binary64.
    let mut a = 1;
    for i in 0..k.min(n - k) {
        a = a * (n - i) / (i + 1);
    }
    a as f64
}
// Fill a fixed Bernstein stencil, abandoning the proof on the first
// unavailable control. All callers request a nonempty array.
fn stencil<T: Copy, const N: usize>(mut get: impl FnMut(usize) -> Option<T>) -> Option<[T; N]> {
    let mut row = [get(0)?; N];
    for (i, p) in row.iter_mut().enumerate().skip(1) {
        *p = get(i)?;
    }
    Some(row)
}

#[derive(Clone, Copy)]
struct H {
    p: X,
    w: I,
}
/// Enclose an entire homogeneous Bernstein product in one roundoff
/// estimate. The input values are the represented lower endpoints. For
/// each axis, M bounds both inputs and D bounds their perturbation.
/// |xy-X Y| <= 2 M D. The radius-squared term obeys the same bound plus
/// `D_r` `M_w²`. The product of binomial coefficients is exact, with sum
/// choose(2t,k). At most N + 10 roundings lie on any path to a sum;
/// for N <= 12, 32 eps exceeds gamma(N+10). Guard magnitudes so that
/// there is no overflow and any additive underflow errors, multiplied
/// by at most two factors <= 1e40, are covered by 1e-160.
fn folded<const N: usize>(p: [[H; 3]; N], r: I) -> Option<([[[f64; 4]; 3]; N], f64)> {
    if N > 12 || !r.is_finite() || r.mag() > 1e40 {
        return None;
    }
    let mut mag = [0f64; 4];
    let mut gap = [0f64; 4];
    let mut out = [[[0.; 4]; 3]; N];
    for (i, row) in p.iter().enumerate() {
        for (j, h) in row.iter().enumerate() {
            for (k, v) in [h.p.x, h.p.y, h.p.z, h.w].into_iter().enumerate() {
                if !v.is_finite() || v.mag() > 1e40 {
                    return None;
                }
                *mag.get_mut(k)? = (*mag.get(k)?).max(v.mag());
                *gap.get_mut(k)? = (*gap.get(k)?).max(v.hi - v.lo);
                *out.get_mut(i)?.get_mut(j)?.get_mut(k)? = v.lo;
            }
        }
    }
    let m = mag.map(iv);
    let d = gap.map(|q| iv(q.next_up()));
    let mut error = (iv(r.hi) - iv(r.lo)) * m[3].square();
    let mut size = iv(0.);
    for k in 0..4 {
        let x = if k == 3 { iv(r.mag()) } else { iv(1.) };
        error = error + iv(2.) * x * (*d.get(k)?) * (*m.get(k)?);
        size = size + x * (*m.get(k)?).square();
    }
    let mass = error + size * iv(32. * f64::EPSILON) + iv(1e-160);
    Some((out, mass.hi))
}
/// Coefficients of |P|² - R² W² for one U index and the five
/// powers of the positive V ratio. Both binomial factors are retained.
fn radial<const N: usize>(m: &[[[f64; 4]; 3]; N], h: f64, r: I, k: usize) -> Option<[I; 5]> {
    let t = N - 1;
    let mut sum = [0.; 5];
    for j in k.saturating_sub(t)..=k.min(t) {
        let i = k - j;
        let w = choose(t, i) * choose(t, j);
        let x = *m.get(i)?;
        let y = *m.get(j)?;
        let dot =
            |a: [f64; 4], b: [f64; 4]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2] - r.lo * a[3] * b[3];
        sum[0] += w * dot(x[0], y[0]);
        sum[1] += w * 4. * dot(x[0], y[1]);
        sum[2] += w * (2. * dot(x[0], y[2]) + 4. * dot(x[1], y[1]));
        sum[3] += w * 4. * dot(x[1], y[2]);
        sum[4] += w * dot(x[2], y[2]);
    }
    let e = (iv(h) * iv(choose(2 * t, k))).hi;
    let a: [I; 5] = stencil(|i| {
        Some({
            let v = (iv(e) * iv(choose(4, i))).hi;
            iv(*sum.get(i)?) + I::new(-v, v)
        })
    })?;
    Some(a)
}
// A tighter bound for the squared radial width when the coarse
// envelope straddles the signature. For a = x cross z, b = y cross z,
// squared length divided by the squared arc scale lies in the hull of
// the two diagonal terms enlarged by |a.b|, since 2|cos sin| <= 1.
fn radius(c: &scx_surface::Cylinder) -> Option<I> {
    use scx_num::expansion::{Expansion, cross3, dot3, vec3};
    let f = c.frame();
    let [x, y, z] = [f.x(), f.y(), f.z()].map(|v| vec3(v.as_vec()));
    let (a, b) = (cross3(&x, &z), cross3(&y, &z));

    let arcs = c.arcs();
    if !arcs.is_turn() || !arcs.span().is_normal() {
        return None;
    }
    let mut squared: Option<I> = None;
    let aa = dot3(&a, &a);
    let bb = dot3(&b, &b);
    let cross = dot3(&a, &b);
    let spread = if cross.sign() < 0 { cross.neg() } else { cross };
    let (a, b) = if aa.sub(&bb).sign() <= 0 {
        (aa, bb)
    } else {
        (bb, aa)
    };
    let low = a.sub(&spread);
    let high = b.add(&spread);
    let square = |v: f64| {
        let v = Expansion::of(v);
        v.mul(&v)
    };
    let size = square(c.radius().mm());
    // At the represented midpoint of each turn arc tau is exactly
    // zero. The rational map yields (1,0) before the constant rotation,
    // so f64 reads the two stored rotation coefficients without error.
    // The following products are expanded before a single enclosure.
    for k in 0..4 {
        let t = (f64::from(k) + 0.5) * arcs.span();
        if !(t.is_finite() && t > f64::from(k) * arcs.span() && t < f64::from(k + 1) * arcs.span())
        {
            return None;
        }
        let piece = arcs.piece(t, scx_nurbs::Approach::Above);
        let (x, y) = arcs.cos_sin(t, piece);
        if !x.is_finite() || !y.is_finite() {
            return None;
        }
        let scale = square(x).add(&square(y)).mul(&size);
        let q = low
            .mul(&scale)
            .enclosure()
            .hull(high.mul(&scale).enclosure());
        squared = Some(squared.map_or(q, |s| s.hull(q)));
    }
    let r = squared?;
    (r.is_finite() && r.lo > 0.).then_some(r)
}
// Bound displacements without treating variations of the rail and its
// weights independently. At a fixed station each rational difference
// (H_j W_0 - H_0 W_j) / W_0² lies in the convex hull of its product
// coefficients divided by their corresponding positive weights.
fn displacement<const N: usize>(p: &[[H; 3]; N]) -> Option<(I, I)> {
    let t = N - 1;
    let mut bound = [0f64; 2];
    for k in 0..=2 * t {
        let mut delta = [vec([0.; 3]); 2];
        let mut wt = iv(0.);
        for i in k.saturating_sub(t)..=k.min(t) {
            let j = k - i;
            let w = iv(choose(t, i) * choose(t, j));
            let h = (*p.get(j)?)[0];
            wt = wt + w * (*p.get(i)?)[0].w * h.w;
            for (s, x) in delta.iter_mut().enumerate() {
                let a = *p.get(i)?.get(s + 1)?;
                *x = *x + (a.p * h.w - h.p * a.w) * w;
            }
        }
        if !wt.lo.is_finite() || wt.lo <= 0. {
            return None;
        }
        for j in 0..2 {
            let d = (*delta.get(j)?).norm() / wt;
            if !d.is_finite() {
                return None;
            }
            *bound.get_mut(j)? = (*bound.get(j)?).max(d.hi);
        }
    }
    Some((iv(2.) * iv(bound[0]), iv(bound[1])))
}
fn positive<const M: usize>(mut x: [I; M], depth: usize) -> Option<bool> {
    if x.iter().all(|v| v.lo > 0.) {
        return Some(true);
    }
    if depth == 0 || x[0].lo <= 0. || x.get(M - 1)?.lo <= 0. {
        return Some(false);
    }
    let mut l = x;
    let mut r = x;
    for i in 1..M {
        for t in 0..M - i {
            *x.get_mut(t)? = ((*x.get(t)?) + (*x.get(t + 1)?)) * iv(0.5);
        }
        *l.get_mut(i)? = x[0];
        *r.get_mut(M - 1 - i)? = *x.get(M - 1 - i)?;
    }
    Some(positive(l, depth - 1)? && positive(r, depth - 1)?)
}
fn close<const N: usize, const M: usize>(
    z: X,
    r: I,
    p: [[H; 3]; N],
    limit: f64,
    cyl: &scx_surface::Cylinder,
) -> Option<f64> {
    let t = N - 1;
    if 2 * N != M + 1 {
        return None;
    }
    let rail = p.iter().map(|q| q[0].p / q[0].w).reduce(hull)?;
    let floor = iv(p.iter().map(|q| q[0].w.lo).fold(f64::INFINITY, f64::min));
    if !floor.lo.is_finite() || floor.lo <= 0. {
        return None;
    }
    let dist = |i: usize| {
        let p = p.map(|q| [q[0], if i == 1 { q[1] } else { q[2] }]);
        let rel = p.iter().map(|q| q[1].w / q[0].w).reduce(I::hull)?;
        let drift = (rail + (-rail))
            * iv(p
                .iter()
                .map(|q| (q[1].w - iv(rel.mid()) * q[0].w).mag())
                .fold(0., f64::max));
        let shift = p
            .iter()
            .map(|q| q[1].p - q[0].p * (q[1].w / q[0].w))
            .reduce(hull)?;
        Some(((shift + drift).norm() / floor).hi)
    };
    let b = iv(2.) * iv(dist(1)?);
    let c = iv(dist(2)?);
    let d = iv((iv(limit) * iv(0.999) / (b + c * iv(limit) / b)).lo);
    let len = d * (b + d * c);
    if !len.is_finite() || len.hi > limit || d.lo <= 0. {
        return None;
    }
    let original = p;
    let p = p.map(|r| {
        r.map(|a| H {
            p: a.p.cross(z),
            w: a.w,
        })
    });
    let (m, h) = folded(p, r)?;
    let mut sign = 0.;
    let mut constant = [iv(0.); M];
    for k in 0..=2 * t {
        let a = radial(&m, h, r, k)?;
        for i in (0..=4).rev() {
            let mut value = iv(0.);
            for j in (i..=4).rev() {
                value = value * d + iv(choose(j, i)) * (*a.get(j)?);
            }
            if !value.is_finite() {
                return None;
            }
            if i == 0 {
                *constant.get_mut(k)? = iv(sign) * value / iv(choose(2 * t, k));
                continue;
            }
            if value.mig() <= 0. {
                return None;
            }
            if sign == 0. {
                sign = value.lo.signum();
            }
            if sign != value.lo.signum() {
                return None;
            }
        }
    }
    if positive(constant, 6)? {
        return Some(len.hi);
    }
    let (b, c) = displacement(&original)?;
    // Use the lower endpoint of the positive step, then verify the
    // actual upper bound on the displacement against the same limit.
    let delta = iv((iv(limit) / (b + c * iv(limit) / b)).lo);
    let len = delta * (b + delta * c);
    if !len.is_finite() || len.hi > limit || delta.lo < d.lo {
        return None;
    }
    // The strictly signed nonconstant coefficients remain signed
    // under a further nonnegative translation. Refine only the
    // constant term, using direct interval dot products on the rail.
    let tight = radius(cyl)?;
    for (k, c) in constant.iter_mut().enumerate() {
        let a = radial(&m, h, r, k)?;
        let mut tail = iv(0.);
        for j in (1..=4).rev() {
            tail = tail * delta + (*a.get(j)?);
        }
        let mut base = iv(0.);
        for i in k.saturating_sub(t)..=k.min(t) {
            let j = k - i;
            let (x, y) = ((*p.get(i)?)[0], (*p.get(j)?)[0]);
            base = base + (x.p.dot(y.p) - tight * x.w * y.w) * iv(choose(t, i) * choose(t, j));
        }
        *c = iv(sign) * (tail * delta + base) / iv(choose(2 * t, k));
        if !c.is_finite() {
            return None;
        }
    }
    if !positive(constant, 6)? {
        return None;
    }
    Some(len.hi)
}
fn single<const N: usize, const M: usize>(
    w: Face<'_>,
    f: Face<'_>,
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
    id: scx_brep::EdgeId,
) -> Option<f64> {
    let Surface::Cylinder(c) = w.surface() else {
        return None;
    };
    let g = f.surface().exact_net()?;
    let u = g.knots(U);
    let uv = f.uv_whole()?;
    if g.degree(U) + 1 != N
        || g.degree(V) != 2
        || g.period(U).is_some()
        || g.period(V).is_some()
        || g.points().ncols() != 3
        || !std::ptr::eq(g, g.formula())
        || !g.knot_vector(V).is_clamped()
        || !g.knot_vector(U).is_clamped()
        || g.domain().intersect(uv)? != uv
        || uv.x_max() > (*u.get(N)?)
        || (*u.get(N)?) != (*u.get(2 * N - 2)?)
        || (g.domain().x_max() > (*u.get(N)?) && (*u.get(2 * N - 1)?) <= (*u.get(N)?))
    {
        return None;
    }
    let edge = f.uses().find(|t| t.edge().id() == id)?;
    if edge.edge().fins().len() != 2 {
        return None;
    }
    let EdgeShape::Curve {
        curve: Curve::Nurbs(p),
        interval,
    } = edge.edge().shape()
    else {
        return None;
    };

    if p.degree() + 1 != p.points().len()
        || p.degree() > 16
        || !p.knot_vector().is_clamped()
        || p.domain() != *interval
        || p.weights().is_some()
    {
        return None;
    }
    let frame = c.frame();
    let center = frame.origin().to_vec().map(iv);
    let z = frame.z().as_vec().map(iv);
    let r = super::radial_width(c)?.square();
    let gp = g.weighted_points()?;
    let gt = g.weights()?;
    if !gt.points().iter().all(|w| *w > 0. && w.is_finite()) {
        return None;
    }
    let mat: [[H; 3]; N] = stencil(|i| {
        Some({
            stencil(|j| {
                Some({
                    let w = iv(*gt.get(i, j)?);
                    H {
                        p: super::controls::relative(*gp.get(i, j)?, center, w),
                        w,
                    }
                })
            })?
        })
    })?;
    let t = p.degree();
    let mut err = 0f64;
    budget.charge((N + t + M) as u64).ok()?;
    stop.check().ok()?;
    for k in 0..N + t {
        let mut sum = vec([0.; 3]);
        let mut den = iv(0.);
        for i in k.saturating_sub(t)..=k.min(N - 1) {
            let j = k - i;
            let h = (*mat.get(i)?)[0];
            let fac = iv(choose(N - 1, i) * choose(t, j));
            sum = sum + (h.p - (vec(*p.points().get(j)?) - center) * h.w) * fac;
            den = den + h.w * fac;
        }
        let d = sum.norm() / den;
        if !d.is_finite() {
            return None;
        }
        err = err.max(d.hi);
    }
    let tol = iv(limit) - iv(err);
    if tol.lo <= 0. {
        return None;
    }
    let val = close::<N, M>(z, r, mat, tol.lo, c)?;
    let result = (iv(val) + iv(err)).hi;
    (result <= limit).then_some(result)
}
fn shared(
    w: Face<'_>,
    f: Face<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
    id: scx_brep::EdgeId,
) -> Option<f64> {
    let Surface::Cylinder(c) = w.surface() else {
        return None;
    };
    let n = f.surface().exact_net()?;
    if n.degree(U) == 11 {
        return single::<12, 23>(w, f, allowed, budget, stop, id);
    }
    if n.degree(U) == 7
        && n.points().nrows() <= 15
        && let Some(d) = single::<8, 15>(w, f, allowed, budget, stop, id)
    {
        return Some(d);
    }
    let dom = n.domain();
    let b = f.uv_whole()?;
    if !std::ptr::eq(n, n.formula())
        || n.degree(U) != 7
        || n.degree(V) != 2
        || n.period(U).is_some()
        || n.period(V).is_some()
        || n.points().ncols() != 3
        || dom.intersect(b)? != b
    {
        return None;
    }
    let wt = n.weights()?;
    let hp = n.weighted_points()?;
    let edge = f.uses().find(|t| t.edge().id() == id)?;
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
    let col = [0, 2]
        .into_iter()
        .find(|&col| n.points().column(col).is_some_and(|p| p.eq(q.points())))?;

    if q.weighted_points().is_some_and(|p| p != q.points())
        || q.knots() != n.knots(U)
        || q.degree() != 7
        || q.weights().is_some_and(|w| w.iter().any(|&v| v != 1.))
        || interval.min() < q.domain().min()
        || interval.max() > q.domain().max()
        || !wt.column(col)?.all(|&x| x == 1.)
        || !hp.column(col)?.eq(q.points())
    {
        return None;
    }
    let k = n.knots(U);
    let len = n.points().nrows();
    if (len - 1) % 7 != 0
        || !k.get(..8)?.iter().all(|&x| x == dom.x_min())
        || !k.get(len..)?.iter().all(|&x| x == dom.x_max())
        || !n.knot_vector(V).is_clamped()
    {
        return None;
    }
    let p0 = c.frame().origin().to_vec().map(iv);
    let z = c.frame().z().as_vec().map(iv);
    let r = super::radial_width(c)?.square();
    let past = (iv(interval.min()) - iv(b.x_min()))
        .hi
        .max((iv(b.x_max()) - iv(interval.max())).hi)
        .max(0.);
    let mut speed: f64 = 0.;
    let mut inside = 0f64;
    let mut overhang = 0f64;
    for i in (0..len - 1).step_by(7) {
        stop.check().ok()?;
        budget.charge(15).ok()?;
        if !((*k.get(i + 7)?) < (*k.get(i + 8)?) && (*k.get(i + 8)?) == (*k.get(i + 14)?)) {
            return None;
        }
        if (*k.get(i + 8)?) < b.x_min().min(interval.min())
            || (*k.get(i + 7)?) > b.x_max().max(interval.max())
        {
            continue;
        }
        let mut data = [[H {
            p: vec([0.; 3]),
            w: iv(1.),
        }; 3]; 8];
        for (j, row) in data.iter_mut().enumerate() {
            for (idx, t) in [col, 1, 2 - col].into_iter().enumerate() {
                let w = iv(*wt.get(i + j, t)?);
                if !w.is_finite() || w.lo <= 0. {
                    return None;
                }
                let h = super::controls::relative(*hp.get(i + j, t)?, p0, w);
                *row.get_mut(idx)? = H { p: h, w };
            }
        }
        // A station inside the shared edge's parameter range
        // has its own point on the edge. For those spans no motion
        // along the rail is required. Only spans extending beyond
        // an end can participate in the path to the clamped point.
        if interval.min() <= (*k.get(i + 7)?) && (*k.get(i + 8)?) <= interval.max() {
            inside = inside.max(close::<8, 15>(z, r, data, allowed, c)?);
        } else {
            for j in 0..7 {
                speed = speed.max(
                    (((*data.get(j + 1)?)[0].p - (*data.get(j)?)[0].p).norm() * iv(7.)
                        / (iv(*k.get(i + 8)?) - iv(*k.get(i + 7)?)))
                    .hi,
                );
            }
            let limit = (iv(allowed) - iv(speed) * iv(past)).lo;
            if limit <= 0. {
                return None;
            }
            overhang = overhang.max(close::<8, 15>(z, r, data, limit, c)?);
        }
    }
    let outer = iv(overhang) + iv(speed) * iv(past);
    if !outer.is_finite()
        || outer.hi > allowed
        || !inside.is_finite()
        || inside > allowed
        || !allowed.is_finite()
    {
        return None;
    }
    Some(inside.max(outer.hi))
}
/// Convex separation from a cylinder on rational patches. A plane is
/// suggested by one radial vector, but every projected control point
/// must be strictly beyond the plane, or strictly in the open disk.
fn disjoint(w: Face<'_>, f: Face<'_>, budget: &mut Budget, stop: &Stop) -> Option<()> {
    let Surface::Cylinder(c) = w.surface() else {
        return None;
    };
    let g = f.surface().exact_net()?;
    let u = g.knots(U);
    let uv = f.uv_whole()?;
    let d = g.degree(U);
    if uv.x_max() <= uv.x_min()
        || d == 0
        || d > 32
        || g.degree(V) != 2
        || g.period(U).is_some()
        || g.period(V).is_some()
        || g.points().ncols() != 3
        || !std::ptr::eq(g, g.formula())
        || !g.knot_vector(V).is_clamped()
        || !g.knot_vector(U).is_clamped()
        || g.domain().intersect(uv)? != uv
    {
        return None;
    }
    let frame = c.frame();
    let center = frame.origin().to_vec().map(iv);
    let z = frame.z().as_vec().map(iv);
    let r = super::radial_width(c)?;
    let gp = g.weighted_points()?;
    let gt = g.weights()?;
    if !gt.points().iter().all(|w| *w > 0. && w.is_finite()) {
        return None;
    }
    let point = |i: usize, j: usize| {
        let v = iv(*gt.get(i, j)?);
        Some((super::controls::relative(*gp.get(i, j)?, center, v)).cross(z) / v)
    };
    let r2 = r.square();
    for i in d..gp.nrows() {
        if !((*u.get(i)?) < (*u.get(i + 1)?)
            && (*u.get(i)?) <= uv.x_max()
            && (*u.get(i + 1)?) >= uv.x_min())
        {
            continue;
        }
        budget.charge((d + 1) as u64).ok()?;
        stop.check().ok()?;
        let axis = point(i - d / 2, 0)?;
        let lim = axis.norm() * r;
        let (mut inside, mut outside) = (true, true);
        for k in i - d..=i {
            for j in 0..3 {
                let p = point(k, j)?;
                inside &= p.norm_squared().hi < r2.lo;
                outside &= p.dot(axis).lo > lim.hi;
            }
        }
        if !inside && !outside {
            // An inconclusive control hull may come from the arc spanning
            // too much angle. Replace the tangent halfspace by an exact
            // homogeneous polynomial over this entire Bezier span.
            if d != 7
                || (*u.get(i)?) != (*u.get(i - d + 1)?)
                || (*u.get(i + 1)?) != (*u.get(i + d)?)
            {
                return None;
            }
            let patch: [[H; 3]; 8] = stencil(|k| {
                Some({
                    stencil(|j| {
                        Some({
                            let v = iv(*gt.get(i - d + k, j)?);
                            H {
                                p: (super::controls::relative(*gp.get(i - d + k, j)?, center, v))
                                    .cross(z),
                                w: v,
                            }
                        })
                    })?
                })
            })?;
            let (m, h) = folded(patch, r2)?;
            let (mut positive, mut negative) = (true, true);
            for k in 0..15 {
                for p in radial(&m, h, r2, k)? {
                    positive &= p.lo > 0.;
                    negative &= p.hi < 0.;
                }
            }
            if !positive && !negative {
                return None;
            }
        }
    }
    Some(())
}

#[cfg(test)]
mod radial_tests {
    use super::*;
    use scx_num::{
        frame::{Frame, Sense},
        units::Length,
        vector3d::{Point3, Vec3},
    };
    use scx_surface::Cylinder;
    // The tight product bound uses an error estimate instead of
    // rounding every product outward. Check all 23 x 5 coefficients
    // against exact expansions for interval inputs of different scales.
    #[test]
    fn rounded_products_enclose_exact_signed_coefficients() {
        use scx_num::expansion::Expansion as E;
        for scale in [1e-24_f64, 1., 1e24] {
            let at = |q: f64| I::new(q.next_down(), q.next_up());
            let p: [[H; 3]; 12] = std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let alpha = i as f64 - 2. * j as f64;
                    let weight = 0.25 + 0.125 * ((i + j) % 7) as f64;
                    H {
                        p: vec([alpha * scale, (1. - alpha) * scale, (2. + alpha) * scale])
                            .map(|x| at(x.lo)),
                        w: at(weight),
                    }
                })
            });
            let r = at(2.5);
            let (m, h) = folded(p, r).unwrap();
            let pick = |x: I| E::of(if x.lo < 0. { x.lo } else { x.hi });
            for k in 0..=22_usize {
                let bound = radial(&m, h, r, k).unwrap();
                for (j, range) in bound.iter().enumerate() {
                    let mut sum = E::of(0.);
                    for i in k.saturating_sub(11)..=k.min(11) {
                        for l in j.saturating_sub(2)..=j.min(2) {
                            let (a, b) = (p[i][l], p[k - i][j - l]);
                            let inner = pick(a.p.x)
                                .mul(&pick(b.p.x))
                                .add(&pick(a.p.y).mul(&pick(b.p.y)))
                                .add(&pick(a.p.z).mul(&pick(b.p.z)))
                                .sub(&pick(r).mul(&pick(a.w)).mul(&pick(b.w)));
                            let factor =
                                choose(11, i) * choose(11, k - i) * choose(2, l) * choose(2, j - l);
                            sum = sum.add(&inner.mul(&E::of(factor)));
                        }
                    }
                    assert!(sum.sub(&E::of(range.lo)).sign() >= 0);
                    assert!(sum.sub(&E::of(range.hi)).sign() <= 0);
                }
            }
        }
    }

    #[test]
    fn small_radial_error_does_not_hide_a_crossing() {
        // S(u,v) = (100 + e(u) + v², v, u). The whole rail may lie
        // inside the cylinder although the first crossing is well
        // within the allowance. A small inward displacement at a
        // single central station can move it outside the allowance.
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(frame, Length::from_mm(100.), Sense::Forward).unwrap();
        let z = vec([0., 0., 1.]);
        let r = super::super::radial_width(&c).unwrap().square();
        let test = |e: [f64; 8]| {
            let p = std::array::from_fn(|i| {
                let z = i as f64 / 7.;
                let x = 100. + e[i];
                [[x, 0., z], [x, 0.5, z], [x + 1., 1., z]].map(|p| H {
                    p: vec(p),
                    w: iv(1.),
                })
            });
            close::<8, 15>(z, r, p, 1e-5, &c)
        };
        assert!(test([0.; 8]).is_some());
        assert!(test([-9.9e-11; 8]).is_some());
        assert!(test([-1.1e-10; 8]).is_none());
        let mut dent = [0.; 8];
        dent[3] = -1e-9;
        assert!(test(dent).is_none());
        dent[3] = 0.;
        dent[7] = -1.1e-10;
        assert!(test(dent).is_none());
    }
    #[test]
    fn positive_different_weights_bound_each_station_displacement() {
        let p: [[H; 3]; 8] = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let w = iv(if (i + j) % 3 == 0 { 0.25 } else { 1.25 });
                H {
                    p: vec([3. * i as f64, j as f64, i as f64 - 15.]) * w,
                    w,
                }
            })
        });
        let (b, c) = displacement(&p).unwrap();
        for j in 0..=50 {
            let t = iv(f64::from(j) / 50.);
            let mut a = p;
            for k in 1..8 {
                for i in 0..8 - k {
                    for l in 0..3 {
                        let (x, y) = (a[i][l], a[i + 1][l]);
                        a[i][l] = H {
                            p: x.p * (iv(1.) - t) + y.p * t,
                            w: x.w * (iv(1.) - t) + y.w * t,
                        };
                    }
                }
            }
            let [x, y, z] = a[0];
            let diff = |q: H| ((q.p * x.w - x.p * q.w) / x.w.square()).norm();
            assert!(diff(y).lo * 2. <= b.hi && diff(z).lo <= c.hi);
        }
    }
}

#[cfg(test)]
mod panels;

// A quarter cylinder on a prism. The adjoining sloping wall is
// represented by a degree (7,2) rational net.
#[test]
fn cylinder_ribbon_on_a_closed_solid() {
    let doc = scx_brep::Document::default();
    let body = scx_record::decode(
        include_bytes!("../../../tests/data/cylinder_ribbon.scxr"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    assert_eq!(body.faces().len(), 6);
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1);
    let mut plain = scx_brep::op::PlainCx::new();
    let result = crate::check(&body, &mut plain.cx(&doc), crate::Scope::Full).unwrap();
    assert!(result.is_proved(), "{result:?}");
}
