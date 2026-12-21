// Written for solidcorex. Apache-2.0.
//! Inward rounds on two meeting, perpendicular, equal cylinder rims.
//! Use the two normal angles as coordinates. The nominal intersection
//! is an ellipse. The stored frames need not be exactly orthonormal,
//! so solve for *two* corrections, including their small difference.
//! Neither a world axis nor an exact floating-point dot product is used.

use super::{
    Blend, Circle, Feet, Hom, Ivl, K, Layout, Point2, Point3, Section, Ser, Size, Surface, Vec3,
    controls, lifted,
};
use scx_num::trig::Trig;

type V = Vec3<Ivl>;
fn unit(v: V) -> Option<V> {
    let len = v.dot(v).sqrt();
    (len.lo > 0.).then(|| v * (Ivl::from(1.) / len))
}
fn lift(v: V) -> Vec3<Ser> {
    v.map(Ser::constant)
}
fn series(x: Ivl, dx: f64) -> Ser {
    Ser::of(core::array::from_fn(|k| match k {
        0 => x,
        1 => Ivl::from(dx),
        _ => Ivl::from(0.),
    }))
}

struct Rim {
    cylinder: crate::Cylinder,
    // Orthonormal transverse directions. z is common to the two rims.
    x: V,
    z: V,
    // In these directions the projected cylinder is an ellipse.
    // G = A A^T for the two projected frame vectors. Store G-I.
    error: [Ivl; 3],
    // Axis origin relative to the stored spine centre, projected.
    shift: [Ivl; 2],
}

impl Rim {
    // A supporting point of A times the unit disk in direction n is
    // G n / sqrt(n.G n). Subtract the nominal n analytically: forming
    // both terms separately loses the cancellation as r approaches R.
    fn correction(&self, radius: Ivl, t: Ser, d: Ser) -> [Ser; 2] {
        let l = Ser::constant;
        let [a, b, c] = self.error.map(l);
        let (s, x) = (t + d).sin_cos();
        let (u, v) = (a * x + b * s, b * x + c * s);
        let e = x * u + s * v;
        let one = l(Ivl::from(1.));
        let w = (one + e).sqrt();
        let dw = e / (w + one);
        let k = l(radius) / w;
        [
            l(self.shift[0]) + (u - x * dw) * k,
            l(self.shift[1]) + (v - s * dw) * k,
        ]
    }

    // Recover the normal from the certified foot using adj(G) times
    // its projected radius. A positive dot and |tan(delta)| < width
    // put its angle on the unique branch in the box.
    fn on_branch(&self, foot: V, t: f64, width: f64) -> bool {
        let [a, b, c] = self.error;
        let (x, y) = (
            foot.dot(self.x) - self.shift[0],
            foot.dot(self.z) - self.shift[1],
        );
        let one = Ivl::from(1.);
        let (u, v) = ((one + c) * x - b * y, (one + a) * y - b * x);
        let (s, c) = Ivl::from(t).sin_cos();
        (v * c - u * s).mag() < ((u * c + v * s) * Ivl::from(width)).lo
    }
}

pub(super) struct Mitre {
    rims: [Rim; 2],
    // Dual to the two transverse directions and their common z.
    basis: [V; 3],
    origin: V,
    p: V,
    q: V,
    radius: Ivl,
    r: Ivl,
}

pub(super) fn frame(blend: &Blend, layout: Layout) -> Option<Mitre> {
    if !matches!(layout, Layout::Arc | Layout::TwoArcs) || blend.touches() {
        return None;
    }
    let (Section::Circle, Size::Constant(r)) = (blend.section(), blend.size()) else {
        return None;
    };
    let scx_curve::Curve::Ellipse(e) = blend.spine().single()? else {
        return None;
    };
    let [first, second] = blend.supports();
    let (Surface::Cylinder(a), Surface::Cylinder(b)) = (first.surface(), second.surface()) else {
        return None;
    };
    if a.radius() != b.radius() || r.mm() >= a.radius().mm() {
        return None;
    }
    let ex = e.frame().x().as_vec();
    let ey = e.frame().y().as_vec() * e.sense().sign();
    let orig = lifted::<Ivl>(e.frame().origin() - Point3::ORIGIN);
    let [za, zb] = [a, b].map(|c| c.frame().z().as_vec());
    // Recognition only. All departures from the ideal frame, including
    // the axis locations and the actual ellipse, enter the proof below.
    let round = 64. * f64::EPSILON;
    if za.dot(zb).abs() > round {
        return None;
    }
    let sign = |v: V, dir: Vec3| v * Ivl::from(v.dot(lifted(dir)).mid().signum());
    let z = sign(unit(lifted::<Ivl>(za).cross(lifted(zb)))?, ey);
    let rim = |c: &crate::Cylinder, side: f64| -> Option<Rim> {
        if side * c.sense().sign() >= 0. {
            return None;
        }
        let f = c.frame();
        let x = sign(unit(z.cross(lifted(f.z().as_vec())))?, ex);
        let delta = lifted::<Ivl>(f.origin() - Point3::ORIGIN) - orig;
        let shift = [delta.dot(x), delta.dot(z)];
        let scale = (f.origin() - Point3::ORIGIN).length()
            + (e.frame().origin() - Point3::ORIGIN).length()
            + c.radius().mm();
        if shift.iter().any(|s| s.mag() > round * scale) {
            return None;
        }
        // Project the frame error, rather than subtracting one from
        // the squared lengths of two interval projections. With Q
        // the stored frame and P = [x z], G - I = Pᵀ(Q Qᵀ - I)P:
        // the columns of P are orthonormal and perpendicular to the
        // cylinder axis by construction. Only the small error matrix
        // then multiplies the uncertainty in the projected directions.
        let [u, v, axis] = [f.x(), f.y(), f.z()].map(|a| lifted::<Ivl>(a.as_vec()));
        let defect = |e: Vec3| {
            let p = lifted::<Ivl>(e);
            u * u.dot(p) + v * v.dot(p) + axis * axis.dot(p) - p
        };
        let [col_x, col_y, col_z] = [Vec3::X, Vec3::Y, Vec3::Z].map(defect);
        let apply = |d: V| col_x * d.x + col_y * d.y + col_z * d.z;
        let error = [x.dot(apply(x)), x.dot(apply(z)), z.dot(apply(z))];
        Some(Rim {
            cylinder: *c,
            x,
            z,
            error,
            shift,
        })
    };
    let rims = [rim(a, first.side().sign())?, rim(b, second.side().sign())?];
    let [x, y] = rims.each_ref().map(|f| f.x);
    let det = x.dot(y.cross(z));
    if !(det.lo > 0. || det.hi < 0.) {
        return None;
    }
    let inv = Ivl::from(1.) / det;
    let basis = [y.cross(z) * inv, z.cross(x) * inv, z];
    let p = lifted::<Ivl>(ex) * Ivl::from(e.semi_x().mm());
    let q = lifted::<Ivl>(ey) * Ivl::from(e.semi_y().mm());
    // Require the spine's major and minor directions to pick this branch.
    if !(x.dot(lifted(ex)).lo > 0.5 && y.dot(lifted(ex)).lo > 0.5 && z.dot(lifted(ey)).lo > 0.99) {
        return None;
    }
    // Each rational quarter turn uses the same rounded sine and cosine.
    let scale =
        (Ivl::from(2.).sqrt() * Ivl::from(core::f64::consts::FRAC_1_SQRT_2)).hull(Ivl::from(1.));
    Some(Mitre {
        rims,
        basis,
        origin: orig,
        p,
        q,
        radius: Ivl::from(a.radius().mm()) * scale,
        r: Ivl::from(r.mm()),
    })
}

impl Mitre {
    // A construction target for the cubic interpolation term alone.
    // Balance the two relative margins: roundoff / target equals
    // target / allowance. Use one relative rounding unit of the rim
    // radius, independent of the placement and of the small offset
    // radius near tangency. Splitting cannot improve the rounding
    // already present in a station or a stored control point.
    pub(super) fn fit_target(&self, allow: f64) -> f64 {
        (self.radius.hi * f64::EPSILON * allow).sqrt()
    }

    // Equal z on both offsets, then the station plane of the stored
    // spine. Factor out the travel shared by both normals and the spine
    // with the half-angle identities, even in the derivative recurrence.
    fn equations(&self, t: Ser, d: [Ser; 2]) -> [Ser; 2] {
        let h = self.radius - self.r;
        let [x, y, z] = self.basis;
        let adjust = |rim: &Rim, angle: Ser| {
            let half = angle * Ser::constant(Ivl::from(0.5));
            let (sh, _) = half.sin_cos();
            let (s, c) = (t + half).sin_cos();
            let k = (sh + sh) * Ser::constant(h);
            let [u, v] = rim.correction(self.radius, t, angle);
            [u - k * s, v + k * c, v]
        };
        // Use the mean and half-difference. Dividing the difference
        // equation by 2 h cos(mean) removes the vanishing factor
        // analytically. The angle box cannot reach the pole.
        let a = adjust(&self.rims[0], d[0] + d[1]);
        let b = adjust(&self.rims[1], d[0] - d[1]);
        let (s, c) = t.sin_cos();
        let df = lift(self.q) * c - lift(self.p) * s;
        let diff = lift((x + y) * h - self.p) * c
            + lift(z * h - self.q) * s
            + lift(x) * a[0]
            + lift(y) * b[0]
            + lift(z) * a[1];
        let (_, along) = (t + d[0]).sin_cos();
        let (across, _) = d[1].sin_cos();
        [
            across + (a[2] - b[2]) / (Ser::constant(h + h) * along),
            diff.dot(df),
        ]
    }
}

impl Mitre {
    // Jacobian columns from the two independent first-order seeds.
    // Invert an interval enclosing every Jacobian in the box. Its
    // nonsingularity also gives uniqueness by the mean-value theorem.
    fn inverse(&self, ts: Ivl, box_d: [Ivl; 2]) -> Option<[[Ivl; 2]; 2]> {
        let t = Ser::constant(ts).to_order(2);
        let [a, b] = box_d;
        let col = |u, v| {
            self.equations(t, [series(a, u).to_order(2), series(b, v).to_order(2)])
                .map(|s| s.at(1))
        };
        let [a, c] = col(1., 0.);
        let [b, d] = col(0., 1.);
        let det = a * d - b * c;
        if !(det.lo > 0. || det.hi < 0.) {
            return None;
        }
        Some([[d / det, -b / det], [-c / det, a / det]])
    }

    pub(super) fn over(
        &self,
        layout: Layout,
        ends: [([Ivl; 4], [f64; 4], f64); 2],
        ts: Ivl,
        o: Vec3,
    ) -> Option<Vec<Hom<Ser>>> {
        let (_, cost) = ts.sin_cos();
        let width = 0.125_f64.min(0.25 * cost.lo.max(-cost.hi));
        if !(width > 0.) {
            return None;
        }
        for ([u, v, s, r], [a, b, c, d], t) in ends {
            for (rim, (i, j, at)) in self
                .rims
                .iter()
                .zip([(u, v, Point2::new(a, b)), (s, r, Point2::new(c, d))])
            {
                let p = rim.cylinder.eval(i, j, at);
                let foot = Vec3::new(p.x, p.y, p.z) - self.origin;
                if !rim.on_branch(foot, t, width) {
                    return None;
                }
            }
        }
        let solve =
            |m: [[Ivl; 2]; 2], g: [Ser; 2], k| m.map(|[a, b]| -a * g[0].at(k) - b * g[1].at(k));
        let wide = [Ivl::new(-width, width); 2];
        let zero = Ivl::from(0.);
        let rhs = self.equations(
            Ser::constant(ts).to_order(1),
            [Ser::constant(zero).to_order(1); 2],
        );
        let mut root = solve(self.inverse(ts, wide)?, rhs, 0);
        // Strict interval Newton inclusion proves existence at every t.
        if !root.iter().all(|d| d.mag() < width) {
            return None;
        }
        // At a knot, contract about the current midpoint. The first
        // image proves the branch but may not locate a displaced
        // station precisely enough to store its endpoint.
        if ts.lo == ts.hi {
            for _ in 0..4 {
                let mid = root.map(|x| Ivl::from(x.mid()));
                let residual = self.equations(
                    Ser::constant(ts).to_order(1),
                    mid.map(|x| Ser::constant(x).to_order(1)),
                );
                let step = solve(self.inverse(ts, root)?, residual, 0);
                let old = root;
                for ((x, m), d) in root.iter_mut().zip(mid).zip(step) {
                    let y = m + d;
                    let (lo, hi) = (x.lo.max(y.lo), x.hi.min(y.hi));
                    debug_assert!(lo <= hi);
                    if !(lo <= hi) {
                        return None;
                    }
                    *x = Ivl::new(lo, hi);
                }
                if root == old {
                    break;
                }
            }
        }
        let inv = self.inverse(ts, root)?;
        let t = series(ts, 1.);
        let mut terms = root.map(|d| {
            let mut a = [zero; K];
            a[0] = d;
            a
        });
        for k in 1..K {
            let g = self.equations(t.to_order(k + 1), terms.map(|c| Ser::of(c).to_order(k + 1)));
            for (row, x) in terms.iter_mut().zip(solve(inv, g, k)) {
                *row.get_mut(k)? = x;
            }
        }
        let [mean, delta] = terms.map(Ser::of);
        let (a, b) = (mean + delta, mean - delta);
        let [x, y, z] = self.basis.map(lift);
        let (sa, ca) = (t + a).sin_cos();
        let (sb, cb) = (t + b).sin_cos();
        let h = Ser::constant(self.radius - self.r);
        let [ax, az] = self.rims[0].correction(self.radius, t, a);
        let [bx, _] = self.rims[1].correction(self.radius, t, b);
        let centre = lift(self.origin - lifted::<Ivl>(o))
            + x * (ca * h + ax)
            + y * (cb * h + bx)
            + z * (sa * h + az);
        let normals = [
            -(lift(self.rims[0].x) * ca + z * sa),
            -(lift(self.rims[1].x) * cb + z * sb),
        ];
        let r = Ser::constant(self.r);
        let feet = Feet {
            f: normals.map(|m| centre - m * r),
            c: centre,
            r,
            m: normals,
            vanishes: true,
            circle: Circle::Great,
        };
        controls(layout, &feet, Vec3::ZERO)
    }
}
