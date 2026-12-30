// Written for solidcorex. Apache-2.0.
//! At fixed V, a ruled patch is affine in U. Its support in any
//! direction reaches a maximum at the trim or a straight join of
//! consecutive trim curves. Inspect these in the actual chart before
//! resorting to global surface intersection.
use super::super::winrail::vec;
use super::super::wintrim::centered_piece;
use super::{Budget, Face, I, Stop, U, V, X, iv};
use scx_brep::UseGeom;
use scx_curve::Curve2;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::NurbsSurface;
struct Bound<'a> {
    m: &'a NurbsSurface<3>,
    o: X,
    dir: X,
    cap: f64,
    stop: &'a Stop,
}
impl Bound<'_> {
    fn span(&self, uv: Point2<I>, budget: &mut Budget) -> Option<bool> {
        if !uv.x.is_finite() || !uv.y.is_finite() {
            return None;
        }
        let m = self.m;
        let d = m.domain();
        let k = m.knots(V);
        let h = (uv.x - iv(d.x_min())) / (iv(d.x_max()) - iv(d.x_min()));
        let mut a = uv.y.lo;
        let end = uv.y.hi;
        let i = k.partition_point(|&v| v <= a);
        // For inner spans the original poles already provide
        // a hull. Only extract clipped pieces near the boundary
        // of the separating half-space, or on an extrapolation.
        if a >= d.y_min() && end <= d.y_max() {
            let from = i.saturating_sub(4).min(m.points().ncols() - 4);
            let to = k.partition_point(|&v| v <= end).min(m.points().ncols());
            let mut inside = true;
            for j in from..to {
                self.stop.check().ok()?;
                budget.charge(1).ok()?;
                let p = vec(*m.points().get(0, j)?) - self.o;
                let q = vec(*m.points().get(1, j)?) - self.o;
                let t = p.dot(self.dir) + (q - p).dot(self.dir) * h;
                if !t.is_finite() || t.hi > self.cap {
                    inside = false;
                    break;
                }
            }
            if inside && from < to {
                return Some(true);
            }
        }
        for b in k
            .get(i..)?
            .iter()
            .copied()
            .take_while(|&v| v < end)
            .chain([end])
        {
            if b == a && a < end {
                continue;
            }
            self.stop.check().ok()?;
            budget.charge(1).ok()?;
            let row = |j| centered_piece::<4>(k, m.points().row(j)?, a, b, Some(self.o));
            for (p, q) in row(0)?.into_iter().zip(row(1)?) {
                let t = p.dot(self.dir) + (q - p).dot(self.dir) * h;
                if !t.is_finite() || t.hi > self.cap {
                    return Some(false);
                }
            }
            a = b;
        }
        Some(true)
    }
    fn curve(&self, c: &Curve2, a: f64, b: f64, depth: u8, budget: &mut Budget) -> Option<()> {
        if self.span(c.enclose_over(a, b), budget)? {
            return Some(());
        }
        let mid = a.midpoint(b);
        if depth == 0 || !(a < mid && mid < b) {
            return None;
        }
        self.curve(c, a, mid, depth - 1, budget)?;
        self.curve(c, mid, b, depth - 1, budget)
    }
}
pub(super) fn prove(
    w: Face<'_>,
    o: X,
    dir: X,
    cap: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let m = w.surface().exact_net()?;
    if m.degree(U) != 1
        || m.knots(V)
            .get(1..m.knots(V).len() - 1)?
            .windows(4)
            .any(|a| a.first() == a.last())
        || w.loops().len() != 1
        || !w.loops().next()?.record().is_outer(w.surface())?
    {
        return None;
    }
    let test = Bound {
        m,
        o,
        dir,
        cap,
        stop,
    };
    let mut ends = Vec::new();
    for u in w.uses() {
        budget.charge(1).ok()?;
        stop.check().ok()?;
        match u.geom() {
            UseGeom::Pcurve { curve, interval: t } => {
                test.curve(curve, t.min(), t.max(), 14, budget)?;
                let a = curve.enclose_over(t.min(), t.min());
                let b = curve.enclose_over(t.max(), t.max());
                let (a, b) = if u.sense() == scx_num::frame::Sense::Forward {
                    (a, b)
                } else {
                    (b, a)
                };
                ends.push((a, b));
            }
            UseGeom::Point(p) => {
                let q = Point2::new(iv(p.x), iv(p.y));
                ends.push((q, q));
            }
        }
    }
    if ends.is_empty() {
        return None;
    }
    for i in 0..ends.len() {
        let a = ends.get(i)?.1;
        let b = ends.get((i + 1) % ends.len())?.0;
        if !test.span(Point2::new(a.x.hull(b.x), a.y.hull(b.y)), budget)? {
            return None;
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::Net;
    #[test]
    fn separate_only_on_a_certified_boundary() {
        let k = |p| KnotVector::new(p, [vec![0.; p + 1], vec![1.; p + 1]].concat()).unwrap();
        let trim = |x| {
            Curve2::Nurbs(
                NurbsCurve::new(k(2), vec![[0., 0.], [x, 0.5], [1., 1.]], None)
                    .unwrap()
                    .into(),
            )
        };
        for shift in [0., 1_048_576., -1_048_576.] {
            let points = [0., 1.]
                .into_iter()
                .flat_map(|u| {
                    (0..4).map(move |i| {
                        let v = f64::from(i) / 3.;
                        [shift + u - v, shift + u, shift + v]
                    })
                })
                .collect();
            let m = NurbsSurface::new(k(1), k(3), Net::new(2, 4, points).unwrap(), None).unwrap();
            let stop = Stop::new();
            let b = Bound {
                m: &m,
                o: Vec3::new(iv(shift), iv(shift), iv(shift)),
                dir: Vec3::new(iv(1.), iv(0.), iv(0.)),
                cap: 0.02,
                stop: &stop,
            };
            let mut work = Budget::unlimited();
            let check = |x, d, w: &mut Budget| b.curve(&trim(x), 0., 1., d, w);
            // The complete box is too wide. The diagonal fits its cap.
            assert!(check(0.5, 0, &mut work).is_none());
            assert!(check(0.5, 10, &mut work).is_some());
            // Same endpoints, but u-v reaches 0.03 at t=1/2.
            assert!(check(0.56, 10, &mut work).is_none());
            assert!(check(0.5, 10, &mut Budget::new(0)).is_none());
            stop.set();
            assert!(check(0.5, 10, &mut work).is_none());
        }
    }
}
