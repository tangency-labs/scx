// Written for solidcorex. Apache-2.0.
//! Certify an exact polynomial ruled surface against a cylinder. Test the
//! radial defect on its trim with Bernstein coefficients.
use scx_brep::{EdgeShape, Face};
use scx_curve::Curve;
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
    vector3d::Vec3,
};
use scx_nurbs_surface::ParamAxis::{U, V};
use scx_surface::Surface;
pub(super) type X = Vec3<I>;
pub(super) fn iv(t: f64) -> I {
    I::from(t)
}
pub(super) fn vec(p: [f64; 3]) -> X {
    Vec3::from_array(p).map(iv)
}
/// Enclose the homogeneous control relative to an origin. Subtract
/// before rounding the product, or the enclosure of a tiny displacement
/// would scale with its distance to the world origin.
pub(super) fn relative(p: [f64; 3], o: X, w: I) -> X {
    if w.lo != w.hi || !w.is_finite() {
        return vec(p) - o * w;
    }
    let one = |v: f64, a: I| {
        if a.lo == a.hi && a.is_finite() && v.is_finite() {
            let t = scx_num::eft::fma(-a.lo, w.lo, v);
            if t.is_finite() {
                return I::new(t.next_down(), t.next_up());
            }
        }
        iv(v) - a * w
    };
    Vec3::new(one(p[0], o.x), one(p[1], o.y), one(p[2], o.z))
}
pub(super) fn hull(a: X, b: X) -> X {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}
fn mid(a: X, b: X) -> X {
    (a + b) * iv(0.5)
}
pub(super) fn split<const N: usize>(mut q: [X; N]) -> Option<[[X; N]; 2]> {
    let mut l = q;
    let mut r = q;
    for i in 1..N {
        for t in 0..N - i {
            *q.get_mut(t)? = mid(*q.get(t)?, *q.get(t + 1)?);
        }
        *l.get_mut(i)? = q[0];
        *r.get_mut(N - 1 - i)? = *q.get(N - 1 - i)?;
    }
    Some([l, r])
}
pub(super) fn choose(n: usize, k: usize) -> f64 {
    // All binomial coefficients through degree 16 are exact in binary64.
    let mut a = 1;
    for i in 0..k.min(n - k) {
        a = a * (n - i) / (i + 1);
    }
    a as f64
}
struct Ruler {
    z: X,
    o: X,
    r2: I,
    limit: f64,
    range: I,
}
impl Ruler {
    fn test<const N: usize>(
        &self,
        a: [X; N],
        d: [X; N],
        depth: usize,
        budget: &mut Budget,
    ) -> Option<f64> {
        budget.charge(1).ok()?;
        let b = a.map(|p| (p - self.o).cross(self.z));
        let y = d.into_iter().reduce(hull)?;
        let grad = iv(2.)
            * (b.into_iter().reduce(hull)? + y.cross(self.z) * self.range).dot(y.cross(self.z));
        if grad.mig() > 0. && grad.is_finite() {
            let t = N - 1;
            let mut max: f64 = 0.;
            for i in 0..=2 * t {
                let c = choose(2 * t, i);
                let mut sum = iv(0.);
                for j in i.saturating_sub(t)..=i.min(t) {
                    sum = sum
                        + iv(choose(t, j) * choose(t, i - j)) * (*b.get(j)?).dot(*b.get(i - j)?);
                }
                let m = (sum / iv(c) - self.r2).mag();
                if !m.is_finite() {
                    return None;
                }
                max = max.max(m);
            }
            let err = (iv(max) * y.norm() / iv(grad.mig())).hi;
            if err < self.limit {
                return Some(err);
            }
        }
        if depth == 0 {
            return None;
        }
        let [l, r] = split(a)?;
        let [u, v] = split(d)?;
        Some(
            self.test(l, u, depth - 1, budget)?
                .max(self.test(r, v, depth - 1, budget)?),
        )
    }
}
pub(super) fn prove(
    w: Face<'_>,
    f: Face<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    match f.surface().exact_net()?.degree(U) {
        3 => inner::<4>(w, f, allowed, budget, stop),
        7 => inner::<8>(w, f, allowed, budget, stop),
        _ => None,
    }
}
fn inner<const N: usize>(
    w: Face<'_>,
    f: Face<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let t = N - 1;
    let Surface::Cylinder(c) = w.surface() else {
        return None;
    };
    let n = f.surface().exact_net()?;
    if !std::ptr::eq(n, n.formula())
        || n.period(U).is_some()
        || n.period(V).is_some()
        || n.degree(U) != t
        || n.degree(V) != 1
        || n.points().ncols() != 2
        || n.weights()
            .is_some_and(|p| p.points().iter().any(|&v| v != 1.))
        || n.weighted_points().is_some_and(|p| p != n.points())
    {
        return None;
    }
    let uv = f.uv_whole()?;
    let dom = n.domain();
    if uv.x_min() < dom.x_min() || uv.x_max() > dom.x_max() {
        return None;
    }
    let edge = f
        .uses()
        .find(|t| w.uses().any(|v| t.edge().id() == v.edge().id()))?;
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
    let col = (0..=1).find(|&col| n.points().column(col).is_some_and(|p| p.eq(q.points())))?;
    if q.weighted_points().is_some_and(|p| p != q.points())
        || q.knots() != n.knots(U)
        || q.degree() != t
        || !n.points().column(col)?.eq(q.points())
        || q.weights().is_some_and(|w| w.iter().any(|&v| v != 1.))
        || interval.min() < q.domain().min()
        || interval.max() > q.domain().max()
    {
        return None;
    }
    let k = n.knots(U);
    let len = n.points().nrows();
    if (len - 1) % t != 0
        || !k.get(..N)?.iter().all(|&x| x == dom.x_min())
        || !k.get(len..)?.iter().all(|&x| x == dom.x_max())
        || n.knots(V) != [dom.y_min(), dom.y_min(), dom.y_max(), dom.y_max()]
    {
        return None;
    }
    let mut range =
        (I::new(uv.y_min(), uv.y_max()) - iv(dom.y_min())) / (iv(dom.y_max()) - iv(dom.y_min()));
    if col == 1 {
        range = iv(1.) - range;
    }
    let mut ruler = Ruler {
        range: range.hull(iv(0.)),
        z: c.frame().z().as_vec().map(iv),
        o: c.frame().origin().to_vec().map(iv),
        r2: super::radial_width(c)?.square(),
        limit: allowed,
    };
    let past = (iv(interval.min()) - iv(uv.x_min()))
        .hi
        .max((iv(uv.x_max()) - iv(interval.max())).hi)
        .max(0.);
    let mut speed: f64 = 0.;
    let mut max: f64 = 0.;
    for i in (0..len - 1).step_by(t) {
        stop.check().ok()?;
        if !((*k.get(i + t)?) < (*k.get(i + N)?) && (*k.get(i + N)?) == (*k.get(i + 2 * t)?)) {
            return None;
        }
        if (*k.get(i + N)?) < uv.x_min().min(interval.min())
            || (*k.get(i + t)?) > uv.x_max().max(interval.max())
        {
            continue;
        }
        let a: [X; N] = super::stencil(|j| Some(vec(*q.points().get(i + j)?)))?;
        let d = super::stencil(|j| Some(vec(*n.points().get(i + j, 1 - col)?) - (*a.get(j)?)))?;
        for j in 0..t {
            speed = speed.max(
                (((*a.get(j + 1)?) - (*a.get(j)?)).norm() * iv(t as f64)
                    / (iv(*k.get(i + N)?) - iv(*k.get(i + t)?)))
                .hi,
            );
        }
        ruler.limit = (iv(allowed) - iv(speed) * iv(past)).lo;
        if ruler.limit <= 0. {
            return None;
        }
        max = max.max(ruler.test(a, d, 5, budget)?);
    }
    let error = (iv(max) + iv(speed) * iv(past)).hi;
    (error <= allowed).then_some(error)
}
/// The squared radius is convex. A supporting line of the radial disk
/// also separates every convex combination of poles lying beyond it.
pub(crate) fn disjoint(c: Face<'_>, f: Face<'_>, budget: &mut Budget, stop: &Stop) -> Option<()> {
    if f.surface().exact_net().is_some_and(|g| g.degree(V) == 3) {
        return super::wintrim::clear(c, f, budget, stop);
    }
    let Surface::Cylinder(c) = c.surface() else {
        return None;
    };
    let n = f.surface().exact_net()?;
    let uv = f.uv_whole()?;
    let dom = n.domain();
    let d = n.degree(U);
    if !std::ptr::eq(n, n.formula())
        || n.period(U).is_some()
        || n.period(V).is_some()
        || d == 0
        || n.degree(V) != 1
        || n.points().ncols() != 2
        || n.weights()
            .is_some_and(|p| p.points().iter().any(|&v| v != 1.))
        || n.weighted_points().is_some_and(|p| p != n.points())
        || uv.x_min() < dom.x_min()
        || uv.x_max() > dom.x_max()
        || n.knots(V) != [dom.y_min(), dom.y_min(), dom.y_max(), dom.y_max()]
    {
        return None;
    }
    let k = n.knots(U);
    let range =
        (I::new(uv.y_min(), uv.y_max()) - iv(dom.y_min())) / (iv(dom.y_max()) - iv(dom.y_min()));
    let radius = super::radial_width(c)?;
    let r = radius.square();
    let origin = c.frame().origin().to_vec().map(iv);
    let z = c.frame().z().as_vec().map(iv);
    let pole = |i| {
        let a = vec(*n.points().get(i, 0)?);
        let b = vec(*n.points().get(i, 1)?);
        let x = (a - origin).cross(z);
        let d = (b - a).cross(z);
        Some([x + d * iv(range.lo), x + d * iv(range.hi)])
    };
    for i in d..n.points().nrows() {
        if (*k.get(i)?) >= (*k.get(i + 1)?)
            || uv.x_min() > (*k.get(i + 1)?)
            || uv.x_max() < (*k.get(i)?)
        {
            continue;
        }
        budget.charge((d + 1) as u64).ok()?;
        stop.check().ok()?;
        let axis = pole(i - d / 2)?[0];
        let lim = axis.norm() * radius;
        let (mut inside, mut outside) = (true, true);
        for j in i - d..=i {
            for p in pole(j)? {
                inside &= p.norm_squared().hi < r.lo;
                outside &= p.dot(axis).lo > lim.hi;
            }
        }
        if !inside && !outside {
            return None;
        }
    }
    Some(())
}

#[cfg(test)]
mod relative_tests {
    use super::*;
    #[test]
    fn unit_weight_does_not_inflate_near_a_large_origin() {
        let o = 1_048_576.;
        let q = relative([o + 0.125, o, o - 0.125], vec([o; 3]), iv(1.));
        for (i, x) in [(q.x, 0.125), (q.y, 0.), (q.z, -0.125)] {
            assert!(i.lo <= x && x <= i.hi);
            assert!(i.hi - i.lo < 1e-14);
        }
        let v = relative([o; 3], vec([o; 3]), I::new(0.75, 1.25));
        assert!(v.x.lo <= -o / 4. && v.x.hi >= o / 4.);
    }
}
