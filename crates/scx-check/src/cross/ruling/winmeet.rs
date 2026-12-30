// Written for solidcorex. Apache-2.0.
//! A ruled strip beside a polynomial wall. For a fixed parameter u
//! write the strip as R(u)+v E(u). Choose any reference sample on
//! the wall W(s,t), s affine in u and t fixed. If there is a crossing,
//! the divided derivatives in s and t between the reference and the
//! crossing annihilate the displacement in the wall when crossed.
//! Thus v = (W-R).N / E.N with N the cross of those derivatives.
//! The correspondence proposed by the pcurve only selects the reference.
use super::winrail::{X, hull, iv, split, vec};
use super::wintrim::piece;
use scx_brep::{EdgeShape, Face, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
};
use scx_nurbs_surface::ParamAxis::{U, V};
struct Cell {
    lo: f64,
    hi: f64,
    box3: X,
    dt: X,
    da: X,
    dd: X,
}
fn apart(a: X, b: X) -> bool {
    (a - b)
        .to_array()
        .iter()
        .any(|d| d.mig() > 0. && d.is_finite())
}
fn rise<const N: usize>(x: [X; 4]) -> Option<[X; N]> {
    let mut q = [x[0]; N];
    q.get_mut(..4)?.copy_from_slice(&x);
    for n in 4..N {
        *q.get_mut(n)? = *q.get(n - 1)?;
        for i in (1..n).rev() {
            *q.get_mut(i)? =
                (*q.get(i)?) + ((*q.get(i - 1)?) - (*q.get(i)?)) * (iv(i as f64) / iv(n as f64));
        }
    }
    Some(q)
}
struct Wall<'a> {
    k: &'a [f64],
    a: &'a [[f64; 3]],
    b: &'a [[f64; 3]],
    pc: &'a Curve2,
    cells: Vec<Cell>,
    lo: f64,
    hi: f64,
    base: f64,
    scale: I,
    strip: I,
    limit: f64,
}
impl Wall<'_> {
    fn prop(&self, u: f64) -> f64 {
        if u >= self.lo && u <= self.hi {
            return self.pc.point(u).y;
        }
        let a = u.clamp(self.lo, self.hi);
        let b = if u < a {
            (a + (a - u)).min(self.hi)
        } else {
            (a - (u - a)).max(self.lo)
        };
        if b == a {
            return self.pc.point(a).y;
        }
        let p = self.pc.point(a).y;
        let q = self.pc.point(b).y;
        p + (q - p) * ((u - a) / (b - a))
    }
    fn visit<const N: usize>(
        &self,
        (l, s): (f64, f64),
        (r, t): (f64, f64),
        a: [X; N],
        e: [X; N],
        depth: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<f64> {
        stop.check().ok()?;
        budget.charge(self.cells.len() as u64).ok()?;
        let span = super::reduce(
            0..N,
            |i| Some((*a.get(i)?) + (*e.get(i)?) * self.strip),
            hull,
        )?;
        let mut lo = s.min(t);
        let mut hi = s.max(t);
        let mut found = false;
        for c in &self.cells {
            if !apart(c.box3, span) {
                found = true;
                lo = lo.min(c.lo);
                hi = hi.max(c.hi);
            }
        }
        if !found {
            return Some(0.);
        }
        if lo < self.cells.first()?.lo || hi > self.cells.last()?.hi {
            return None;
        }
        let m = l.midpoint(r);
        let fixed = (iv(self.pc.point(m.clamp(self.lo, self.hi)).x) - iv(self.base)) / self.scale;
        let mut dt = None;
        let mut ds = None;
        for c in &self.cells {
            if c.hi <= lo || c.lo >= hi {
                continue;
            }
            dt = Some(dt.map_or(c.dt, |d| hull(d, c.dt)));
            let deriv = c.da + c.dd * fixed;
            ds = Some(ds.map_or(deriv, |p| hull(p, deriv)));
        }
        let normal = dt?.cross(ds?);
        let speed = e.into_iter().reduce(hull)?;
        let det = speed.dot(normal);
        if det.is_finite() && det.mig() > 0. {
            let g = piece::<4>(self.k, self.a, s, t)?;
            let h = piece::<4>(self.k, self.b, s, t)?;
            let w: [X; N] = rise(super::stencil(|i| {
                Some((*g.get(i)?) + ((*h.get(i)?) - (*g.get(i)?)) * fixed)
            })?)?;
            let d = super::reduce(
                0..N,
                |i| Some(((*w.get(i)?) - (*a.get(i)?)).dot(normal)),
                I::hull,
            )?;
            let v = d / det;
            let error = ((iv(v.mag()) + iv((-self.strip.lo).max(0.))) * speed.norm()).hi;
            if error.is_finite() && error <= self.limit {
                return Some(error);
            }
        }
        if depth == 0 || m <= l || m >= r {
            return None;
        }
        let [a0, a1] = split(a)?;
        let [e0, e1] = split(e)?;
        let x = self.prop(m).clamp(s.min(t), s.max(t));
        let left = self.visit((l, s), (m, x), a0, e0, depth - 1, budget, stop)?;
        let right = self.visit((m, x), (r, t), a1, e1, depth - 1, budget, stop)?;
        Some(left.max(right))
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
    let edge = w
        .uses()
        .find(|t| f.uses().any(|v| t.edge().id() == v.edge().id()))?;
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
    let mut strip =
        (I::new(uv.y_min(), uv.y_max()) - iv(dom.y_min())) / (iv(dom.y_max()) - iv(dom.y_min()));
    if col == 1 {
        strip = iv(1.) - strip;
    }
    if f.uses()
        .any(|u| !matches!(u.edge().shape(), EdgeShape::Curve { .. }))
    {
        return None;
    }
    let gap = f.accuracy().map_or(0., |p| p.length().mm());
    let limit = (iv(allowed) - iv(gap)).lo;
    if limit <= 0. {
        return None;
    }
    let UseGeom::Pcurve {
        curve: pc,
        interval: trim,
    } = edge.geom()
    else {
        return None;
    };
    if interval != trim {
        return None;
    }
    let m = w.surface().exact_net()?;
    let wd = m.domain();
    let b = w.uv_whole()?;
    if !std::ptr::eq(m, m.formula())
        || m.degree(U) != 1
        || m.degree(V) != 3
        || m.period(V).is_some()
        || m.period(U).is_some()
        || m.points().nrows() != 2
        || m.weights().is_some()
        || m.knots(U) != [wd.x_min(), wd.x_min(), wd.x_max(), wd.x_max()]
    {
        return None;
    }
    let scale = iv(wd.x_max()) - iv(wd.x_min());
    let range = (I::new(b.x_min(), b.x_max()) - iv(wd.x_min())) / scale;
    let mut wall = Wall {
        k: m.knots(V),
        a: m.points().row(0)?,
        b: m.points().row(1)?,
        pc,
        cells: Vec::new(),
        lo: interval.min(),
        hi: interval.max(),
        base: wd.x_min(),
        scale,
        strip,
        limit,
    };
    let s0 = wall.prop(uv.x_min());
    let s1 = wall.prop(uv.x_max());
    let mut lo = b.y_min().min(s0).min(s1).min(wd.y_min());
    let max = b.y_max().max(s0).max(s1).max(wd.y_max());
    let last = wall.k.len() - 4;
    if wall.k.windows(5).any(|a| a.first() == a.last())
        || wall
            .k
            .get(1..last)?
            .windows(4)
            .any(|a| a.first() == a.last())
    {
        return None;
    }
    for &hi in wall.k.get(4..last)?.iter().chain([&max]) {
        if lo >= hi {
            continue;
        }
        budget.charge(1).ok()?;
        let p = piece::<4>(wall.k, wall.a, lo, hi)?;
        let q = piece::<4>(wall.k, wall.b, lo, hi)?;
        let d: [X; 4] = super::stencil(|j| Some((*q.get(j)?) - (*p.get(j)?)))?;
        let fac = iv(3.) / (iv(hi) - iv(lo));
        let diff = |a: [X; 4]| {
            super::reduce(
                0..3,
                |i| Some(((*a.get(i + 1)?) - (*a.get(i)?)) * fac),
                hull,
            )
        };
        let box3 = super::reduce(0..4, |i| Some((*p.get(i)?) + (*d.get(i)?) * range), hull)?;
        wall.cells.push(Cell {
            lo,
            hi,
            da: diff(p)?,
            dd: diff(d)?,
            dt: d.into_iter().reduce(hull)?,
            box3,
        });
        lo = hi;
    }
    let mut worst: f64 = 0.;
    for i in (0..len - 1).step_by(t) {
        stop.check().ok()?;
        if !((*k.get(i + t)?) < (*k.get(i + N)?) && (*k.get(i + N)?) == (*k.get(i + 2 * t)?)) {
            return None;
        }
        let l = (*k.get(i + t)?).max(uv.x_min());
        let r = (*k.get(i + N)?).min(uv.x_max());
        if l >= r {
            continue;
        }
        let s = wall.prop(l);
        let h = wall.prop(r);
        if !s.is_finite() || !h.is_finite() {
            return None;
        }
        let mut links = vec![(l, s), (r, h)];
        for &target in wall.k.get(4..last)? {
            if target <= s.min(h) || target >= s.max(h) {
                continue;
            }
            let mut a = l;
            let mut b = r;
            for _ in 0..24 {
                let x = a.midpoint(b);
                if (wall.prop(x) < target) == (s < h) {
                    a = x;
                } else {
                    b = x;
                }
            }
            links.push((a.midpoint(b), target));
        }
        links.sort_by(|x, y| x.0.total_cmp(&y.0));
        links.dedup();
        let mut rows = [[0.; 3]; N];
        for (j, p) in rows.iter_mut().enumerate() {
            *p = *n.points().get(i + j, 1 - col)?;
        }
        for ab in links.windows(2) {
            let (x, y) = (ab.first()?.0, ab.get(1)?.0);
            if x >= y {
                return None;
            }
            let (a, b) = if x == (*k.get(i + t)?) && y == (*k.get(i + N)?) {
                (
                    super::stencil(|j| Some(vec(*q.points().get(i + j)?)))?,
                    rows.map(vec),
                )
            } else {
                let mut knots = [x; 16];
                knots.get_mut(..N)?.fill(*k.get(i + t)?);
                knots.get_mut(N..2 * N)?.fill(*k.get(i + N)?);
                (
                    piece::<N>(k, q.points(), x, y)?,
                    piece::<N>(knots.get_mut(..2 * N)?, &rows, x, y)?,
                )
            };
            let e = super::stencil(|j| Some((*b.get(j)?) - (*a.get(j)?)))?;
            let err = wall.visit(*ab.first()?, *ab.get(1)?, a, e, 9, budget, stop)?;
            worst = worst.max(err);
        }
    }
    Some(worst)
}
