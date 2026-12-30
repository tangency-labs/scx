// Written for solidcorex. Apache-2.0.
//! Separate a plane from an active rational hull. A meeting inside
//! a certified boundary strip is allowed only for a same-shell pair.
use scx_brep::{EdgeShape, Face, UseGeom};
use scx_curve::Curve2;
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
    vector3d::Vec3,
};
use scx_nurbs_surface::ParamAxis::{U, V};
use scx_surface::Surface;
type X = Vec3<I>;
fn iv(t: f64) -> I {
    I::from(t)
}
fn vec(p: [f64; 3]) -> X {
    Vec3::from_array(p).map(iv)
}
fn hull(a: X, b: X) -> X {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}
fn room(f: Face<'_>, allowed: f64, budget: &mut Budget, stop: &Stop) -> Option<I> {
    // Face accuracy omits uses covered by their own edge records. The
    // distance to the lifted trim must include those gaps as well.
    let zone = f.resolution()?.zone().mm();
    let mut gap = 0.0_f64;
    for u in f.uses() {
        budget.charge(1).ok()?;
        stop.check().ok()?;
        if !matches!(u.edge().shape(), EdgeShape::Curve { .. }) {
            return None;
        }
        // PF2744: a missing record can hide a lift as large as the
        // resolution. Measure the lift or reserve its full allowance.
        let lift = crate::gaps::trim_bound_until(u, [u.bound()], zone, budget, stop)?;
        stop.check().ok()?;
        gap = gap.max(lift);
    }
    let margin = iv(allowed) - iv(gap);
    (margin.lo > 0. && margin.is_finite()).then_some(margin)
}
struct Support {
    x: I,
    y: I,
    side: I,
}
impl Support {
    fn uv(&self, x: I, y: I) -> I {
        self.x * x + self.y * y
    }
    fn contains(
        &self,
        c: &Curve2,
        a: f64,
        b: f64,
        depth: usize,
        budget: &mut Budget,
    ) -> Option<()> {
        budget.charge(1).ok()?;
        let p = c.enclose_over(a, b);
        if self.uv(p.x, p.y).hi <= self.side.lo {
            return Some(());
        }
        match c {
            Curve2::Line(_) => {
                for t in [a, b] {
                    let p = c.enclose_over(t, t);
                    if !self.uv(p.x, p.y).hi.is_finite()
                        || self.uv(p.x, p.y).hi > self.side.lo
                        || !self.side.lo.is_finite()
                    {
                        return None;
                    }
                }
                Some(())
            }
            Curve2::Nurbs(n)
                if n.weights().is_none() && n.domain().min() <= a && b <= n.domain().max() =>
            {
                budget.charge(n.points().len() as u64).ok()?;
                n.points()
                    .iter()
                    .all(|&[x, y]| self.uv(iv(x), iv(y)).hi <= self.side.lo)
                    .then_some(())
            }
            Curve2::Circle(_) if depth > 0 => {
                let mid = a.midpoint(b);
                if !(a < mid && mid < b) {
                    return None;
                }
                self.contains(c, a, mid, depth - 1, budget)?;
                self.contains(c, mid, b, depth - 1, budget)
            }
            _ => None,
        }
    }
    fn select(
        w: Face<'_>,
        sample: X,
        axes: [X; 2],
        room: I,
        budget: &mut Budget,
        accept: impl Fn(&Support, &mut Budget) -> bool,
    ) -> Option<Self> {
        let uv = w.uv_whole()?;
        for t in w.uses() {
            budget.charge(1).ok()?;
            let UseGeom::Pcurve { curve, interval } = t.geom() else {
                return None;
            };
            if !matches!(curve, Curve2::Line(_) | Curve2::Nurbs(_)) {
                continue;
            }
            let a = curve.point(interval.min());
            let b = curve.point(interval.max());
            let mut x = iv(b.y - a.y);
            let mut y = iv(a.x - b.x);
            if (x * (iv(uv.x_min().midpoint(uv.x_max())) - iv(a.x))
                + y * (iv(uv.y_min().midpoint(uv.y_max())) - iv(a.y)))
            .lo > 0.
            {
                x = -x;
                y = -y;
            }
            let scale = x.square() + y.square();
            let speed = (axes[0] * x + axes[1] * y).norm();
            if speed.lo <= 0. || !speed.is_finite() {
                continue;
            }
            let d = room * scale / speed;
            let side = x * iv(a.x) + y * iv(a.y) + d * iv(0.25);
            let mut q = Self { x, y, side };
            if q.uv(sample.x, sample.y).hi < (side - d).lo {
                continue;
            }
            let mut held = true;
            for u in w.uses() {
                let UseGeom::Pcurve { curve, interval } = u.geom() else {
                    return None;
                };
                if q.contains(curve, interval.min(), interval.max(), 40, budget)
                    .is_none()
                {
                    held = false;
                    break;
                }
            }
            if held {
                q.side = side - d;
                if accept(&q, budget) {
                    return Some(q);
                }
            }
            if budget.used() > budget.limit() {
                return None;
            }
        }
        None
    }
}
struct Sides {
    extra: Option<Support>,
    left: I,
    right: I,
    low: I,
    high: I,
}
impl Sides {
    fn separates(&self, poles: &(impl Iterator<Item = X> + Clone)) -> Option<()> {
        let bound = poles.clone().reduce(hull)?;
        if bound.z.is_finite() && bound.z.mig() > 0. {
            return Some(());
        }
        for side in 0..(4 + usize::from(self.extra.is_some())) {
            let mut lo = f64::NEG_INFINITY;
            let mut hi = f64::INFINITY;
            let mut valid = true;
            for p in poles.clone() {
                let x = match side {
                    0 => p.x - self.right,
                    1 => self.left - p.x,
                    2 => p.y - self.high,
                    3 => self.low - p.y,
                    _ => {
                        let q = self.extra.as_ref()?;
                        q.uv(p.x, p.y) - q.side
                    }
                };
                if !x.is_finite() || !p.z.is_finite() {
                    return None;
                }
                if p.z.lo > 0. {
                    lo = lo.max((-x / p.z).hi);
                } else if p.z.hi < 0. {
                    hi = hi.min((-x / p.z).lo);
                } else if x.lo < 0. {
                    valid = false;
                    break;
                } else {
                    if p.z.hi > 0. {
                        lo = lo.max((-x / iv(p.z.hi)).hi);
                    }
                    if p.z.lo < 0. {
                        hi = hi.min((-x / iv(p.z.lo)).lo);
                    }
                }
                if lo > hi {
                    valid = false;
                    break;
                }
            }
            if valid && lo <= hi && lo != f64::INFINITY && hi != f64::NEG_INFINITY {
                return Some(());
            }
        }
        None
    }
}
// Keep the same proof order for every grant. Cap only this scan,
// and let the caller report exhaustion of the pair budget.
const WORK: u64 = 1 << 14;
pub(in crate::cross) fn prove(
    a: Face<'_>,
    b: Face<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let mut share = Budget::new(budget.remaining().min(WORK));
    let ok = trial(a, b, allowed, &mut share, stop);
    budget.record(share.used().min(WORK));
    ok.filter(|()| share.used() <= share.limit())
}
// In a nonperiodic plane, every point of the trimmed face is behind
// any supporting line of the whole boundary, including endpoint joins.
// Along that line's outward normal it reaches the boundary in at most
// the width of the strip. A second covector, the normal to the plane,
// is free to tilt a separating plane without changing the support line.
// Work in actual frame coordinates and include both representations of
// the weighted points. The active spans' positive hull suffices.
fn trial(a: Face<'_>, b: Face<'_>, allowed: f64, budget: &mut Budget, stop: &Stop) -> Option<()> {
    let (w, f) = if matches!(a.surface(), Surface::Plane(_)) {
        (a, b)
    } else {
        (b, a)
    };
    let Surface::Plane(p) = w.surface() else {
        return None;
    };
    let Surface::Nurbs(n) = f.surface() else {
        return None;
    };
    for face in [a, b] {
        super::trims_read(
            face.uses().map(scx_brep::Use::geom),
            &mut super::paid(budget, stop),
        )?;
        if face.record().is_bounded_region() != Some(true) {
            return None;
        }
    }
    // A collapsed boundary is an apex, not an ordinary rim. Leave
    // the incident walls to the existing singular contact check.
    if f.uses()
        .any(|u| matches!(u.edge().shape(), EdgeShape::Collapsed))
    {
        return None;
    }
    let dom = n.domain();
    let b = f.uv_whole()?;
    if !std::ptr::eq(n.as_ref(), n.formula())
        || n.weights().is_some() != n.weighted_points().is_some()
        || dom.intersect(b)? != b
        || [U, V]
            .iter()
            .any(|&axis| n.period(axis).is_some() || !n.knot_vector(axis).is_clamped())
        || n.points().nrows().checked_mul(n.points().ncols())? > 8192
    {
        return None;
    }
    let frame = p.frame();
    let o = frame.origin().to_vec().map(iv);
    let [x, y, z] = [frame.x(), frame.y(), frame.z()].map(|v| v.as_vec().map(iv));
    let det = x.dot(y.cross(z));
    if !det.is_finite() || det.mig() <= 0. {
        return None;
    }
    let (u, v, r) = (y.cross(z) / det, z.cross(x) / det, x.cross(y) / det);
    let uv = w.uv_whole()?;
    let m = room(w, allowed, budget, stop)?;
    let dx = m / x.norm();
    let dy = m / y.norm();
    let mut sides = Sides {
        extra: None,
        left: iv(uv.x_min()) + dx,
        right: iv(uv.x_max()) - dx,
        low: iv(uv.y_min()) + dy,
        high: iv(uv.y_max()) - dy,
    };
    let (du, dv) = (n.degree(U), n.degree(V));
    let (ku, kv) = (n.knots(U), n.knots(V));
    if du == 0 || dv == 0 || !(b.x_min() < b.x_max() && b.y_min() < b.y_max()) {
        return None;
    }
    budget.charge((ku.len() + kv.len()) as u64).ok()?;
    let mut cells = Vec::new();
    let mut ww = Vec::new();
    let mut seen = false;
    for (knots, d) in [(ku, du), (kv, dv)] {
        if knots
            .get(d + 1..knots.len() - d - 1)?
            .windows(d + 1)
            .any(|a| a.first() == a.last())
        {
            return None;
        }
    }
    for i in du..n.points().nrows() {
        if (*ku.get(i)?) >= b.x_max()
            || (*ku.get(i + 1)?) <= b.x_min()
            || (*ku.get(i)?) >= (*ku.get(i + 1)?)
        {
            continue;
        }
        stop.check().ok()?;
        for j in dv..n.points().ncols() {
            if (*kv.get(j)?) >= b.y_max()
                || (*kv.get(j + 1)?) <= b.y_min()
                || (*kv.get(j)?) >= (*kv.get(j + 1)?)
            {
                continue;
            }
            // Both intervals have positive length. Repeated end knots
            // are covered by continuity; skip discontinuous surfaces.
            if (i > du && (*ku.get(i - du)?) == (*ku.get(i)?))
                || (j > dv && (*kv.get(j - dv)?) == (*kv.get(j)?))
            {
                return None;
            }
            budget.charge(((du + 1) * (dv + 1)) as u64).ok()?;
            seen = true;
            cells.clear();
            ww.clear();
            for a in i - du..=i {
                for h in j - dv..=j {
                    let mut q = vec(*n.points().get(a, h)?);
                    if let (Some(t), Some(p)) = (n.weights(), n.weighted_points()) {
                        let wt = *t.get(a, h)?;
                        if !(wt > 0. && wt.is_finite()) {
                            return None;
                        }
                        q = hull(q, vec(*p.get(a, h)?) / iv(wt));
                    }
                    let e = q - o;
                    let value = Vec3::new(e.dot(u), e.dot(v), e.dot(r));
                    if !value.to_array().iter().all(|q| q.is_finite()) {
                        return None;
                    }
                    cells.push(value);
                    ww.push(if let Some(t) = n.weights() {
                        iv(*t.get(a, h)?)
                    } else {
                        iv(1.)
                    });
                }
            }
            if sides.separates(&cells.iter().copied()).is_some() {
                continue;
            }
            {
                let margin = r.norm() * iv(allowed);
                let mut clear = false;
                for (a, e, lo, hi, stride, count) in [
                    (
                        (*kv.get(j)?),
                        (*kv.get(j + 1)?),
                        b.y_min(),
                        b.y_max(),
                        1,
                        dv + 1,
                    ),
                    (
                        (*ku.get(i)?),
                        (*ku.get(i + 1)?),
                        b.x_min(),
                        b.x_max(),
                        dv + 1,
                        du + 1,
                    ),
                ] {
                    for (high, skip) in [(false, iv(lo) - iv(a)), (true, iv(e) - iv(hi))] {
                        if skip.lo <= 0. {
                            continue;
                        }
                        budget.charge(2 * cells.len() as u64).ok()?;
                        if clears_end(
                            &cells,
                            &ww,
                            stride,
                            count,
                            high,
                            skip / (iv(e) - iv(a)),
                            margin,
                        ) {
                            clear = true;
                            break;
                        }
                    }
                    if clear {
                        break;
                    }
                }
                if clear {
                    continue;
                }
            }
            // If a nonuniform edge leaves an extension outside its
            // active span, enclose only the part used by this face.
            if ((*ku.get(i)?) < b.x_min() || (*ku.get(i + 1)?) > b.x_max())
                && (*ku.get(i - du + 1)?) == (*ku.get(i)?)
                && (*ku.get(i + 1)?) == (*ku.get(i + du)?)
                && du <= 16
            {
                budget
                    .charge(((du + 1) * (du + 1) * (dv + 1)) as u64)
                    .ok()?;
                let lo = (*ku.get(i)?).max(b.x_min());
                let hi = (*ku.get(i + 1)?).min(b.x_max());
                for col in 0..=dv {
                    let at = |row| row * (dv + 1) + col;
                    let mut row = Vec::with_capacity(du + 1);
                    for l in 0..=du {
                        let w = if let Some(t) = n.weights() {
                            iv(*t.get(i - du + l, j - dv + col)?)
                        } else {
                            iv(1.)
                        };
                        row.push(((*cells.get(at(l))?) * w, w));
                    }
                    // Left and right subdivisions of one homogeneous
                    // Bezier span. Keep positive coefficients only.
                    if lo > (*ku.get(i)?) {
                        let t =
                            (iv(lo) - iv(*ku.get(i)?)) / (iv(*ku.get(i + 1)?) - iv(*ku.get(i)?));
                        for k in (1..=du).rev() {
                            for q in 0..k {
                                let (p, w) = *row.get(q)?;
                                let (r, d) = *row.get(q + 1)?;
                                *row.get_mut(q)? =
                                    (p * (iv(1.) - t) + r * t, w * (iv(1.) - t) + d * t);
                            }
                        }
                    }
                    if hi < (*ku.get(i + 1)?) {
                        let t = (iv(hi) - iv(lo)) / (iv(*ku.get(i + 1)?) - iv(lo));
                        for k in 1..=du {
                            for q in (k..=du).rev() {
                                let (p, w) = *row.get(q - 1)?;
                                let (r, d) = *row.get(q)?;
                                *row.get_mut(q)? =
                                    (p * (iv(1.) - t) + r * t, w * (iv(1.) - t) + d * t);
                            }
                        }
                    }
                    for (l, (p, w)) in row.into_iter().enumerate() {
                        if !(w.is_finite() && w.lo > 0.) {
                            return None;
                        }
                        *cells.get_mut(at(l))? = p / w;
                        *ww.get_mut(at(l))? = w;
                    }
                }
            }
            let separated = |q: &Sides, budget: &mut Budget| -> Option<()> {
                if q.separates(&cells.iter().copied()).is_some() {
                    return Some(());
                }
                if dv != 2 || n.points().ncols() != 3 || q.extra.is_none() {
                    return None;
                }
                // Subdivide the clipped quadratic sections in homogeneous
                // coordinates. Every test is still on the entire tensor cell.
                let h: Vec<_> = cells.iter().zip(&ww).map(|(&p, &w)| (p * w, w)).collect();
                halves(q, &h, 14, &mut 48, budget, stop)
            };
            if separated(&sides, budget).is_none() {
                sides.extra = Support::select(
                    w,
                    cells.iter().copied().reduce(hull)?,
                    [x, y],
                    m,
                    budget,
                    |support, budget| {
                        let q = Sides {
                            extra: Some(Support {
                                x: support.x,
                                y: support.y,
                                side: support.side,
                            }),
                            ..sides
                        };
                        separated(&q, budget).is_some()
                    },
                );
                sides.extra.as_ref()?;
            }
        }
    }
    seen.then_some(())
}

fn halves(
    q: &Sides,
    points: &[(X, I)],
    depth: usize,
    remaining: &mut usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    stop.check().ok()?;
    *remaining = remaining.checked_sub(1)?;
    budget.charge(points.len() as u64).ok()?;
    if depth == 0 {
        return None;
    }
    let mut lower = Vec::with_capacity(points.len());
    let mut upper = Vec::with_capacity(points.len());
    let mid = |(a, b): (X, I), (c, d): (X, I)| ((a + c) * iv(0.5), (b + d) * iv(0.5));
    for v in points.as_chunks::<3>().0 {
        let ab = mid(*v.first()?, *v.get(1)?);
        let bc = mid(*v.get(1)?, *v.get(2)?);
        let m = mid(ab, bc);
        lower.extend([(*v.first()?), ab, m]);
        upper.extend([m, bc, (*v.get(2)?)]);
    }
    for p in [lower, upper] {
        if q.separates(&p.iter().map(|&(x, w)| x / w)).is_none() {
            halves(q, &p, depth - 1, remaining, budget, stop)?;
        }
    }
    Some(())
}

// On any positive knot span [a,b], the first active B-spline basis
// function is (b-u)^degree divided by degree factors b-k with k<=a.
// Thus for degree >= 1 its contribution is at most (b-u)/(b-a).
// The last one is bounded symmetrically. If the trim skips a strip,
// a control row extending into that strip need not defeat separation.
// Apply the partition of unity to the *homogeneous* signed heights,
// allowing arbitrary positive and unequal weights. All other bases
// have nonnegative coefficients. A zero lower bound proves nothing.
fn clears_end(
    cells: &[X],
    weights: &[I],
    stride: usize,
    count: usize,
    high: bool,
    skip: I,
    margin: I,
) -> bool {
    if !skip.is_finite() || skip.lo <= 0. || skip.hi > 1. || !margin.is_finite() {
        return false;
    }
    let index = |i: usize| if stride == 1 { i % count } else { i / stride };
    for sign in [1., -1.] {
        let mut row = f64::INFINITY;
        let mut others = f64::INFINITY;
        for (i, (&p, &w)) in cells.iter().zip(weights).enumerate() {
            let h = (iv(sign) * p.z - margin) * w;
            if !h.is_finite() {
                return false;
            }
            if index(i) == if high { count - 1 } else { 0 } {
                row = row.min(h.lo);
            } else {
                others = others.min(h.lo);
            }
        }
        if row.is_finite() && others.is_finite() && others > 0. {
            let h = iv(others) * skip + iv(row.min(others)) * (iv(1.) - skip);
            if h.is_finite() && h.lo > 0. {
                return true;
            }
        }
    }
    false
}
#[cfg(test)]
mod faces {
    use super::*;
    use scx_brep::{Brep, Document, FaceId};
    use scx_num::{frame::Frame, units::Length};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use std::sync::Arc;

    // Both trims remain exact. The tensor-product patch reaches the
    // plane z=1 at its centre for sag=4, and crosses it for sag>4.
    fn panel(sag: f64) -> (Brep, FaceId) {
        let doc = Document::default();
        let m = scx_testkit::bodies::made::block(
            &Frame::WORLD,
            [1., 1., 2.].map(Length::from_mm),
            &doc,
        )
        .unwrap();
        let f = m.faces.top;
        let mut draft = m.body.into_draft();
        let mut p = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                let z = if i == 1 && j == 1 { 2. - sag } else { 2. };
                p.push([0.5 * f64::from(i), 0.5 * f64::from(j), z]);
            }
        }
        let knots = || KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let n = NurbsSurface::new(
            knots(),
            knots(),
            Net::new(3, 3, p).unwrap(),
            Some(Net::new(3, 3, vec![1.; 9]).unwrap()),
        )
        .unwrap();
        draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(n));
        let b = draft.finish(&doc).map_err(|x| x.cause).unwrap().0;
        (b, f)
    }
    #[test]
    fn actual_hulls_decline_tangency_and_crossing_in_either_order() {
        let m = scx_testkit::bodies::made::block(
            &Frame::WORLD,
            [Length::from_mm(1.); 3],
            &Document::default(),
        )
        .unwrap();
        let face = m.body.face(m.faces.top).unwrap();
        for sag in [0.25, 4., 5.] {
            let (body, id) = panel(sag);
            let other = body.face(id).unwrap();
            for (a, b) in [(face, other), (other, face)] {
                let stop = Stop::new();
                let run = |budget: &mut Budget| prove(a, b, 1e-5, budget, &stop);
                let mut large = Budget::new(2 * WORK);
                let proved = run(&mut large).is_some();
                assert_eq!(proved, sag < 4.);
                assert!(large.used() > 0 && large.used() <= WORK);
                let mut small = Budget::new(large.used() - 1);
                assert!(run(&mut small).is_none());
                assert!(small.used() > small.limit());
                let mut exact = Budget::new(large.used());
                assert_eq!(run(&mut exact).is_some(), proved);
                assert_eq!(exact.used(), large.used());
                stop.set();
                assert!(run(&mut Budget::unlimited()).is_none());
            }
        }
    }
}
#[cfg(test)]
mod trim_tests {
    use super::*;
    #[test]
    fn clipped_positive_hulls_account_for_weights_sign_and_direction() {
        let cell = |z: f64| X::new(iv(0.), iv(0.), iv(z));
        for stride in [1, 2] {
            for high in [true, false] {
                for sign in [1., -1.] {
                    let end = |i: usize| (i / stride) % 2 == usize::from(high);
                    let cells: [X; 4] =
                        std::array::from_fn(|i| cell(sign * if end(i) { -1. } else { 1. }));
                    let weights: [I; 4] = std::array::from_fn(|i| iv(if end(i) { 3. } else { 1. }));
                    let clear = |skip: f64, margin: f64| {
                        clears_end(&cells, &weights, stride, 2, high, iv(skip), iv(margin))
                    };
                    // A rational bilinear patch with signed height
                    // (4t-3)/(3-2t) crosses at 3/4, not 1/2.
                    assert!(!clear(0.65, 0.));
                    assert!(!clear(0.75, 0.));
                    assert!(clear(0.76, 0.));
                    assert!(!clear(0.76, 0.03));
                    assert!(!clear(0., 0.));
                }
            }
        }
    }
    #[test]
    fn nonuniform_spans_reject_true_crossings_and_tangencies_for_every_multiplicity() {
        // The signed polynomial numerator of the rational height is
        // p*(u-3) or choose(p,2)*(u-3)^2 on the span [0,4]. Its
        // B-spline coefficients are its symmetric multiaffine blossom
        // at the next p knots. All coefficients are small integers;
        // dividing by a power-of-two weight introduces no roundoff.
        for degree in 1..=16 {
            for left in 1..=degree {
                for right in 1..=degree {
                    let knots = [
                        vec![-7.; degree + 1],
                        vec![0.; left],
                        vec![4.; right],
                        vec![11.; degree + 1],
                    ]
                    .concat();
                    let count = degree + 1;
                    let first = left;
                    assert_eq!(knots[first + degree], 0.);
                    assert_eq!(knots[first + degree + 1], 4.);
                    let mut linear = Vec::new();
                    let mut square = Vec::new();
                    for i in first..first + count {
                        let (mut h, mut q) = (0., 0.);
                        for &k in &knots[i + 1..=i + degree] {
                            q += h * (k - 3.);
                            h += k - 3.;
                        }
                        linear.push(h);
                        square.push(q);
                    }
                    for stride in [1, 3] {
                        for high in [false, true] {
                            let mut cells = Vec::new();
                            let mut weights = Vec::new();
                            for i in 0..3 * count {
                                let j = (i / stride) % count;
                                let j = if high { degree - j } else { j };
                                let w = [0.25, 1., 2., 8.][(i + j) % 4];
                                weights.push(iv(w));
                                cells.push((j, w));
                            }
                            let check = |values: &[f64], skip: f64| {
                                let points = cells
                                    .iter()
                                    .map(|&(j, w)| X::new(iv(0.), iv(0.), iv(values[j] / w)))
                                    .collect::<Vec<_>>();
                                clears_end(&points, &weights, stride, count, high, iv(skip), iv(0.))
                            };
                            for skip in [0.125, 0.5, 0.75] {
                                assert!(!check(&linear, skip));
                                if degree >= 2 {
                                    assert!(!check(&square, skip));
                                }
                            }
                            let mut outside = vec![1.; count];
                            outside[0] = -0.125;
                            assert!(check(&outside, 0.25));
                        }
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod rim {
    use super::prove;
    use crate::{Finding, faces_cross_pairs};
    use scx_brep::{
        Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
        ShellRecord, UseGeom, VertexId, VertexRecord,
    };
    use scx_curve::{Curve, Curve2, Line};
    use scx_num::{
        budget::{Budget, Stop},
        extent1d::Extent1d,
        frame::{Frame, Sense},
        vector3d::Point3,
    };
    use scx_num::{tol::coincidence_reach_3d, units::Accuracy};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Plane, Surface};
    fn knots() -> KnotVector {
        KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap()
    }
    // A connected open sheet extruding a folded profile along Y. The
    // third patch crosses the first at (delta,y,0), halfway along its
    // quadratic section. The middle patch keeps their rims disjoint.
    // The first 3D edge may lie at -gap while the UV rim stays at x=0.
    fn folded(delta: f64, gap: f64) -> Brep {
        let doc = Document::default();
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let range = Extent1d::new(0., 1.).unwrap();
        let edge = |d: &mut Draft, p, q, ends: [VertexId; 2]| {
            d.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Line(
                        Line::through(Point3::from_array(p), Point3::from_array(q)).unwrap(),
                    ),
                    interval: range,
                },
                ends,
            ))
            .unwrap()
        };
        let shift = 2e-6;
        let quad = || KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let profile = [
            [-gap, 0.],
            [1., 0.],
            [delta - shift, 1.],
            [delta - shift, -1.],
        ]
        .map(|[x, z]| {
            let row = [[x, 0., z], [x, 1., z]];
            let vs = row.map(|p| {
                d.add_vertex(VertexRecord::new(Point3::from_array(p)))
                    .unwrap()
            });
            let side = edge(&mut d, row[0], row[1], vs);
            (row, vs, side)
        });
        for (i, pair) in profile.windows(2).enumerate() {
            let &[(a, v, left), (b, w, right)] = pair else {
                unreachable!()
            };
            let m = [[delta + shift, 0., 0.], [delta + shift, 1., 0.]];
            let [bottom, top] = [0, 1].map(|j| {
                if i == 2 {
                    let curve = Curve::Nurbs(
                        NurbsCurve::new(quad(), vec![a[j], m[j], b[j]], None)
                            .unwrap()
                            .into(),
                    );
                    d.add_edge(EdgeGeom::new(
                        EdgeShape::Curve {
                            curve,
                            interval: range,
                        },
                        [v[j], w[j]],
                    ))
                    .unwrap()
                } else {
                    edge(&mut d, a[j], b[j], [v[j], w[j]])
                }
            });
            let uses = [
                (bottom, Sense::Forward, [0., 0.], [1., 0.]),
                (right, Sense::Forward, [1., 0.], [1., 1.]),
                (top, Sense::Reversed, [0., 1.], [1., 1.]),
                (left, Sense::Reversed, [0., 0.], [0., 1.]),
            ]
            .into_iter()
            .map(|(id, sense, start, end)| {
                EdgeUse::new(
                    id,
                    sense,
                    UseGeom::Pcurve {
                        curve: Curve2::Nurbs(
                            NurbsCurve::new(knots(), vec![start, end], None)
                                .unwrap()
                                .into(),
                        ),
                        interval: range,
                    },
                )
            })
            .collect();
            let s = if i == 0 {
                Surface::Plane(Plane::new(Frame::WORLD))
            } else if i == 2 {
                Surface::Nurbs(
                    NurbsSurface::new(
                        quad(),
                        knots(),
                        Net::new(3, 2, [a, m, b].concat()).unwrap(),
                        None,
                    )
                    .unwrap()
                    .into(),
                )
            } else {
                Surface::Nurbs(
                    NurbsSurface::new(
                        knots(),
                        knots(),
                        Net::new(2, 2, [a, b].concat()).unwrap(),
                        None,
                    )
                    .unwrap()
                    .into(),
                )
            };
            d.add_face(FaceRecord::new(
                s,
                [shell, shell],
                vec![LoopRecord::new(uses)],
            ))
            .unwrap();
        }
        d.finish(&doc).map_err(|e| e.cause).unwrap().0
    }

    #[test]
    fn unshared_rim_counts_the_distance_to_the_edge() {
        let stop = Stop::new();
        let allowance = coincidence_reach_3d(
            Document::default().resolution(),
            Accuracy::ZERO,
            Accuracy::ZERO,
            1.,
        )
        .mm();
        for (ratio, lift, clean) in [(0.5, 0., true), (2., 0., false), (0.5, 0.8, false)] {
            let body = folded(ratio * allowance, lift * allowance);
            let mut faces = body.faces();
            let a = faces.next().unwrap();
            let b = faces.nth(1).unwrap();
            assert!(
                a.uses().all(
                    |u| u.bound().is_none() && b.uses().all(|v| u.edge().id() != v.edge().id())
                )
            );
            for (p, q) in [(a, b), (b, a)] {
                let mut ample = Budget::unlimited();
                assert_eq!(prove(p, q, allowance, &mut ample, &stop).is_some(), clean);
            }
            // The grant must not change which contacts count as crossings.
            for grant in [2 * super::WORK - 1, 5_000_000] {
                let mut budget = Budget::new(grant);
                let (findings, open) =
                    faces_cross_pairs(&body, &[(a.id(), b.id())], &mut budget, &stop).unwrap();
                assert!(open.is_empty());
                assert!(budget.used() < grant);
                if clean {
                    assert!(findings.is_empty());
                } else {
                    assert!(
                        matches!(findings.as_slice(),[Finding::FacesCross { depth, allowed, .. }] if depth.lower() > allowed.mm())
                    );
                }
            }
        }
    }
}
