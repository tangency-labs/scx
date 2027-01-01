// Written for solidcorex. Apache-2.0.
//! Certify a polynomial ruled surface against a ring (`ring`, by the
//! distance to the middle circle) or a cylinder (by the radial defect
//! on its trim with Bernstein coefficients).
//!
//! **The cylinder proof.** Write `O` and `Z` for the cylinder's origin and axis and `R` for its radial
//! width (`radial_width`): a point `P` is on the whole cylinder only if `|(P-O) x Z| = R`. The
//! cylinder's own trim is never read, so what holds here holds for any part of it.
//!
//! *A shared edge along the net* (`Ruler`). The strip is `A(t) + s D(t)`, and `A` is the net's
//! column whose controls and knots are the edge's own, so `A(t)` is a point of the edge. The
//! squared width `F(s)` of a ruling has `F(0) - R^2 = m`, the edge's own defect, bounded by the
//! Bernstein coefficients of `|(A-O) x Z|^2`. At a common point `F(s) = R^2`, and by the mean value
//! theorem `|s| <= |m| / |F'|`, with `F'` enclosed over the part of every ruling the face has,
//! `s = 0` included. The point is then at most `|s| |D|` from the edge's curve. Where the face
//! runs on past the edge's end, the way back to the end is added, by the curve's greatest speed.
//! No span clears where `F'` may be zero, as it is on a ruling that reaches the middle of its chord.
//!
//! *No shared edge* (`disjoint`). Each point of a span is in the hull of its poles. All of them
//! inside the disk of radius `R`, or all beyond one line that supports it, keep the span off the
//! cylinder: strictly, so two faces that touch are never cleared.
//!
//! A net whose rulings run along U is `trace_strip`'s. All of it is in interval arithmetic, and a
//! span that shows nothing leaves the pair to the search.
use super::controls::{X, choose, hull, iv, stencil, vec};
use scx_brep::{EdgeShape, Face};
use scx_curve::Curve;
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
};
use scx_nurbs_surface::ParamAxis::{U, V};
use scx_surface::Surface;
// Use the same capped scan for every grant. The calculation
// uses the whole cylinder or ring. For a ring read both trims too.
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
    let mut share = budget.part(budget.remaining().min(WORK));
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
        (Surface::Cylinder(_) | Surface::Torus(_), Surface::Nurbs(n)) => (a, b, n),
        (Surface::Nurbs(n), Surface::Cylinder(_) | Surface::Torus(_)) => (b, a, n),
        _ => return None,
    };
    if !(n.degree(V) == 1 || (n.degree(U) == 1 && n.degree(V) == 3)) {
        return None;
    }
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
            // Counted first: both proofs need it, and it bounds the walk of the seam tests.
            if edge.fins().len() != 2 || super::super::seam(edge, f) || super::super::seam(edge, w)
            {
                return None;
            }
            if matches!(w.surface(), Surface::Torus(_)) {
                ring(w, f, allowed, budget, stop, id)
            } else if n.degree(V) == 1 {
                shared(w, f, allowed, budget, stop, id).map(|_| ())
            } else {
                super::trace_strip::prove(w, f, allowed, budget, stop, id).map(|_| ())
            }
        }
        _ => None,
    }
}

/// A step beside a ring's axis (#3663). For every point of the ruled
/// face the same u on its rim leads to the shared edge and, there, to
/// a point of the torus. Measure both gaps on that entire interval.
/// Neither a shared edge nor its recorded accuracy proves this by itself.
fn ring(
    w: Face<'_>,
    f: Face<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
    id: scx_brep::EdgeId,
) -> Option<()> {
    use scx_brep::UseGeom;
    use scx_curve::Curve2;
    let (Surface::Torus(t), Surface::Nurbs(n)) = (w.surface(), f.surface()) else {
        return None;
    };
    let dom = n.domain();
    let uv = f.uv_whole()?;
    if !std::ptr::eq(n.as_ref(), n.formula())
        || n.period(U).is_some()
        || n.period(V).is_some()
        || n.degree(V) != 1
        || n.points().ncols() != 2
        || n.knots(V) != [dom.y_min(), dom.y_min(), dom.y_max(), dom.y_max()]
        || !uv.is_contained_by(&dom, 0.)
        || n.weights()
            .is_some_and(|p| p.points().iter().any(|&v| v != 1.))
        || n.weighted_points().is_some_and(|p| p != n.points())
    {
        return None;
    }
    let rim = f.uses().find(|u| u.edge().id() == id)?;
    let EdgeShape::Curve {
        curve: curve @ Curve::Nurbs(edge),
        interval,
    } = rim.edge().shape()
    else {
        return None;
    };
    let UseGeom::Pcurve {
        curve: pc @ Curve2::Line(line),
        interval: on,
    } = rim.geom()
    else {
        return None;
    };
    if on != interval
        || on.min() > uv.x_min()
        || on.max() < uv.x_max()
        || line.origin().x != 0.
        || line.direction().x != 1.
        || line.direction().y != 0.
        || ![dom.y_min(), dom.y_max()].contains(&line.origin().y)
    {
        return None;
    }
    let other = rim
        .edge()
        .uses_on(|face| face.id() == w.id())
        .next()?
        .geom();
    let UseGeom::Pcurve {
        curve: trim,
        interval: over,
    } = other
    else {
        return None;
    };
    if over != interval {
        return None;
    }
    {
        let mut pay = super::paid(budget, stop);
        pay(edge.knots().len() as u64)?;
        super::trims_read(std::iter::once(other), &mut pay)?;
    }
    let width = allowed / 16.;
    if width == 0. {
        return None;
    }
    let aim = scx_surface::Aim::Bound {
        allowance: allowed,
        width,
    };
    let rail = scx_surface::pcurve_edge_gap(f.surface(), pc, curve, on, aim, budget, stop)
        .ok()?
        .upper();
    if !rail.is_finite() || rail >= allowed {
        return None;
    }
    let rail = iv(rail);

    // Work in the torus's own coordinates. The stored frame need not
    // be exactly orthogonal. Bound the inverse's operator norm by
    // the square root of the largest absolute row sum of its Gram matrix.
    let frame = t.frame();
    let [x, y, z] = [frame.x(), frame.y(), frame.z()].map(|v| v.as_vec().map(iv));
    let det = x.dot(y.cross(z));
    if !det.is_finite() || det.mig() == 0. {
        return None;
    }
    let dual = [y.cross(z), z.cross(x), x.cross(y)].map(|v| v / det);
    let local = |v: X| scx_num::vector3d::Vec3::from_array(dual.map(|row| row.dot(v)));
    let stretch = dual
        .map(|v| dual.into_iter().fold(iv(0.), |s, w| s + iv(v.dot(w).mag())))
        .into_iter()
        .reduce(I::hull)?
        .sqrt();

    // h = hypot(rho - R, z) is distance to the middle circle, so
    // 1-Lipschitz in these coordinates. The rounded arc rotations
    // scale the meridian and the radial direction once each.
    let big = iv(t.major().mm());
    let scale = super::arc_scale_for_arcs(scx_curve::arcs::Arcs::turn(1.))?.sqrt();
    let tube = iv(t.minor().mm()) * scale;
    if !tube.is_finite() || tube.hi >= big.lo {
        return None;
    }
    let pad = ((big + tube) * (scale - iv(1.))).mag();
    let height = tube + I::new(-pad, pad);
    let origin = frame.origin().to_vec().map(iv);
    let degree = n.degree(U);
    let mut factor = 0.0_f64;
    for (i, &[lo, hi]) in n
        .knots(U)
        .array_windows::<2>()
        .enumerate()
        .take(n.points().nrows())
        .skip(degree)
    {
        if lo == hi || lo > uv.x_max() || hi < uv.x_min() {
            continue;
        }
        super::paid(budget, stop)(degree as u64 + 1)?;
        // Both endpoints and the ruling vector use the same nonnegative
        // basis. Their control hulls cover every ruling in this span.
        let (p, d) = super::controls::reduce(
            i - degree..=i,
            |j| {
                let a = vec(*n.points().get(j, 0)?) - origin;
                let b = vec(*n.points().get(j, 1)?) - origin;
                Some((hull(a, b), b - a))
            },
            |(p, d), (q, e)| (hull(p, q), hull(d, e)),
        )?;
        let (p, v) = (local(p), local(d));
        let rho = (p.x.square() + p.y.square()).sqrt();
        if !rho.is_finite() || rho.lo <= 0. {
            return None;
        }
        // Along A + s D the derivative of h^2/2 must stay away
        // from zero, including at the far end of every ruling.
        let slope = (rho - big) * (p.x * v.x + p.y * v.y) / rho + p.z * v.z;
        if !slope.is_finite() || slope.mig() <= 0. {
            return None;
        }
        // By the mean value theorem, distance along a ruling is at
        // most this factor times the change of h^2/2, from either end.
        let rate = d.norm() / iv(slope.mig());
        if !rate.is_finite() {
            return None;
        }
        factor = factor.max(rate.hi);
    }
    if factor <= 0. || !height.is_finite() || !stretch.is_finite() {
        return None;
    }

    // At a common point P and its rim point A, |h(P) - h(A)| is at
    // most the width of height plus stretch times the two trim gaps.
    // Their sum also bounds how far A is from a point on the torus.
    // Bound (h(P) + h(A))/2 assuming the second gap at most allowed.
    // Solve for the gap that still puts P within allowed of the edge.
    // Asking for a narrower bracket can spend the whole pair grant.
    let mean = iv(height.hi) + stretch * (rail + iv(allowed)) * iv(0.5);
    let spread = iv(height.hi) - iv(height.lo);
    let room = (iv(allowed) - rail) / iv(factor) / mean;
    let limit = ((room - spread) / stretch - rail).lo.min(allowed);
    if !limit.is_finite() || limit <= 0. {
        return None;
    }
    let aim = scx_surface::Aim::Against(limit);
    let gap = scx_surface::pcurve_edge_gap(w.surface(), trim, curve, on, aim, budget, stop)
        .ok()?
        .upper();
    (gap <= limit).then_some(())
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
fn shared(
    w: Face<'_>,
    f: Face<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
    id: scx_brep::EdgeId,
) -> Option<f64> {
    match f.surface().exact_net()?.degree(U) {
        3 => inner::<4>(w, f, allowed, budget, stop, id),
        7 => inner::<8>(w, f, allowed, budget, stop, id),
        _ => None,
    }
}
fn inner<const N: usize>(
    w: Face<'_>,
    f: Face<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
    id: scx_brep::EdgeId,
) -> Option<f64> {
    let t = N - 1;
    let Surface::Cylinder(c) = w.surface() else {
        return None;
    };
    let n = f.surface().exact_net()?;
    if !std::ptr::eq(n, n.formula())
        || !n.knot_vector(U).is_clamped()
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
    let edge = f.uses().find(|t| t.edge().id() == id)?;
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
        let a: [X; N] = stencil(|j| Some(vec(*q.points().get(i + j)?)))?;
        let d = stencil(|j| Some(vec(*n.points().get(i + j, 1 - col)?) - (*a.get(j)?)))?;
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
fn disjoint(c: Face<'_>, f: Face<'_>, budget: &mut Budget, stop: &Stop) -> Option<()> {
    if f.surface().exact_net().is_some_and(|g| g.degree(V) == 3) {
        return super::trace_strip::clear(c, f, budget, stop);
    }
    let Surface::Cylinder(c) = c.surface() else {
        return None;
    };
    let n = f.surface().exact_net()?;
    let uv = f.uv_whole()?;
    let dom = n.domain();
    let d = n.degree(U);
    if !std::ptr::eq(n, n.formula())
        || !n.knot_vector(U).is_clamped()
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
mod tests;
