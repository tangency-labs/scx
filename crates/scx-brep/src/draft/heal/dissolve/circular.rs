// Written for solidcorex. Apache-2.0.
//! A ruled rational strip may be a cylinder with a finite knot domain.
//! Its rim suggests the cylinder. Prove the whole strip, not just the rim.
use super::{Brep, Budget, Curve, EdgeShape, FaceId, Stop, Surface, precision};
use scx_num::{extent2d::Extent2d, interval::Ivl, vector3d::Vec3};
use scx_nurbs_surface::{
    NurbsSurface,
    ParamAxis::{U, V},
};
use scx_surface::Cylinder;

impl Brep {
    /// The cylinder given by a circular boundary of a quadratic rational
    /// strip, if all its spans agree to roundoff and its normals agree
    /// over the whole face. Does not change the body or its trim curves.
    /// No answer on unsupported nets, cancellation or an exhausted budget.
    pub fn circular_wall(&self, id: FaceId, budget: &mut Budget, stop: &Stop) -> Option<Cylinder> {
        let f = self.face(id)?;
        let Surface::Nurbs(net) = f.surface() else {
            return None;
        };
        if !matches!((net.degree(U), net.degree(V)), (1, 2) | (2, 1)) || net.weights().is_none() {
            return None;
        }
        let mut rim = None;
        for u in f.uses() {
            stop.check().ok()?;
            budget.charge(1).ok()?;
            match u.edge().shape() {
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => {
                    rim.get_or_insert(c);
                }
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } => {}
                _ => return None,
            }
        }
        let a = rim?;
        let uv = f.uv_box()?;
        let tol = precision(self, id)?.zone();
        let k = Cylinder::new(*a.frame(), a.radius(), a.sense()).ok()?;
        certify(net, &k, uv, tol.mm(), budget, stop)?;
        let side =
            scx_surface::normals_oppose(&Surface::Cylinder(k), f.surface(), &uv, tol, budget, stop)
                .ok()??;
        if !side.owed.is_empty() || side.short.is_some() {
            return None;
        }
        if side.opposed {
            Cylinder::new(*a.frame(), a.radius(), a.sense().reversed()).ok()
        } else {
            Some(k)
        }
    }
}

// For t in [-d,1+d], the absolute Bernstein basis sums to at most
// (1+2d)^degree. An end trim may lie just beyond a clamped end knot.
// Bound those continuations as well, without clipping any parameter.
fn growth([a, b]: [f64; 2], [s, r]: [f64; 2], lo: f64, hi: f64) -> Option<Ivl> {
    let left = (Ivl::from(a) - Ivl::from(lo)) / (Ivl::from(b) - Ivl::from(a));
    let right = (Ivl::from(hi) - Ivl::from(r)) / (Ivl::from(r) - Ivl::from(s));
    if !(a < b && s < r && left.is_finite() && right.is_finite()) {
        return None;
    }
    Some(Ivl::from(1.) + Ivl::from(2.) * Ivl::from(left.hi.max(right.hi).max(0.)))
}

// A positive-weight (2,1) Bezier patch on each interval. For points
// P_i with weights w_i, put D_i=(P_i-O) x Z. In the product basis the
// numerator of squared radial error is the sum of
// w_i w_j (D_i.D_j - r² Z.Z) B_i B_j. Combining equal powers *before*
// bounding avoids losing the cancellation between adjacent controls.
// Divide by the positive weight squared and Z.Z to get rho² - r².
// |rho²-r²| <= tol(2r-tol) implies |rho-r| <= tol for 0<tol<r.
fn certify(
    n: &NurbsSurface<3>,
    c: &Cylinder,
    uv: Extent2d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let (turn, along, u, v) = if n.degree(U) == 2 {
        (U, V, uv.x_interval(), uv.y_interval())
    } else {
        (V, U, uv.y_interval(), uv.x_interval())
    };
    if !std::ptr::eq(n, n.formula())
        || n.period(turn).is_some()
        || n.period(along).is_some()
        || !(0. < tol && tol < c.radius().mm())
    {
        return None;
    }
    let t = n.knots(turn);
    let &[h0, h1, h2, h3] = n.knots(along) else {
        return None;
    };
    let &[first, a, b, after, ..] = t else {
        return None;
    };
    let &[.., before, d, e, last] = t else {
        return None;
    };
    if h0 != h1
        || h2 != h3
        || first != a
        || a != b
        || d != e
        || e != last
        || !t.len().is_multiple_of(2)
    {
        return None;
    }
    let term = growth([b, after], [before, d], u.min(), u.max())?.square()
        * growth([h1, h2], [h1, h2], v.min(), v.max())?;
    let o = c.frame().origin().to_vec().map(Ivl::from);
    let z = c.frame().z().as_vec().map(Ivl::from);
    let z2 = z.dot(z);
    let r = Ivl::from(c.radius().mm());
    let weights = n.weights()?;
    for (piece, knots) in t.windows(6).step_by(2).enumerate() {
        stop.check().ok()?;
        budget.charge(1).ok()?;
        let &[_, p, q, x, y, _] = knots else {
            return None;
        };
        if p != q || x != y || q >= x {
            return None;
        }
        let zero = Ivl::from(0.);
        let mut controls = [[(Vec3::new(zero, zero, zero), zero); 2]; 3];
        let mut lo = f64::INFINITY;
        let mut hi = 0.0_f64;
        let mut reach = 0.0_f64;
        for (i, (row, m)) in controls.iter_mut().zip([1., 2., 1.]).enumerate() {
            for (j, pair) in row.iter_mut().enumerate() {
                let k = 2 * piece + i;
                let (a, b) = if turn == U { (k, j) } else { (j, k) };
                let wt = *weights.get(a, b)?;
                lo = lo.min(wt);
                hi = hi.max(wt);
                let delta = Vec3::from_array(*n.points().get(a, b)?).map(Ivl::from) - o;
                // Enclose both the Euclidean control and its cached,
                // rounded homogeneous coordinates used during evaluation.
                let wp = Vec3::from_array(*n.weighted_points()?.get(a, b)?).map(Ivl::from);
                let delta = delta.hull(wp.map(|x| x / Ivl::from(wt)) - o);
                let len = delta.dot(delta).sqrt();
                if !len.is_finite() {
                    return None;
                }
                reach = reach.max(len.hi);
                *pair = (delta.cross(z), Ivl::from(wt) * Ivl::from(m));
            }
        }
        // Inside, the weights average to at least their minimum. Outside,
        // the total negative basis mass is at most (term-1)/2.
        let minw = Ivl::from(lo) - Ivl::from(hi) * (term - Ivl::from(1.));
        if !minw.is_finite() || minw.lo <= 0. {
            return None;
        }
        let mut coeff = [[zero; 3]; 5];
        for (i, row) in controls.iter().enumerate() {
            for (j, &(p, a)) in row.iter().enumerate() {
                for (k, col) in controls.iter().enumerate() {
                    for (l, &(q, b)) in col.iter().enumerate() {
                        let cell = coeff.get_mut(i + k)?.get_mut(j + l)?;
                        *cell = *cell + (p.dot(q) - r.square() * z2) * a * b;
                    }
                }
            }
        }
        // Include the same rounding of the cylinder frame as on_analytic.
        // Total absolute normalised weight is one plus twice the
        // mass of the negative weights, zero inside the knot box.
        let reach =
            Ivl::from(reach) * (Ivl::from(1.) + (term - Ivl::from(1.)) * Ivl::from(hi) / minw);
        let left = Ivl::from(tol) - Ivl::from(16. * f64::EPSILON) * (reach + r);
        if !left.is_finite() || left.lo <= 0. {
            return None;
        }
        let allowed = left * (r + r - left) * minw.square() * z2;
        for (row, m) in coeff.iter().zip([1., 4., 6., 4., 1.]) {
            for (&q, k) in row.iter().zip([1., 2., 1.]) {
                let err = q * term.square();
                let bound = allowed * Ivl::from(m * k);
                if !err.is_finite() || !bound.is_finite() || err.mag() > bound.lo {
                    return None;
                }
            }
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_num::{
        frame::{Frame, Sense},
        units::Length,
        vector3d::Point3,
    };

    #[test]
    fn the_rim_cannot_hide_a_distorted_quarter() {
        let c = Cylinder::new(
            Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(4.),
            Sense::Forward,
        )
        .unwrap();
        let uv = Extent2d::from_bounds(0., -2., 4. * core::f64::consts::PI, 2.).unwrap();
        let n = c.to_nurbs(&uv).unwrap();
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let tol = 64. * f64::EPSILON * 8.;
        assert!(certify(&n, &c, uv, tol, &mut budget, &stop).is_some());
        assert!(certify(&n, &c, uv, tol, &mut Budget::new(0), &stop).is_none());
        let mut pts = n.points().clone();
        if let Some([q, ..]) = pts.row_mut(1) {
            q[0] += 1e-8;
        }
        let disturbed = n.with_points(pts).unwrap();
        assert!(certify(&disturbed, &c, uv, tol, &mut budget, &stop).is_none());
        let elliptic = n.points().map(|&[x, y, z]| [x, 1.001 * y, z]);
        assert!(
            certify(
                &n.with_points(elliptic).unwrap(),
                &c,
                uv,
                tol,
                &mut budget,
                &stop
            )
            .is_none()
        );
    }
}
