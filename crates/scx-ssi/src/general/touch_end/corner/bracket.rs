// Written for solidcorex. Apache-2.0.
//! A span beside a crossing corner proved by brackets (row PF2533).
//!
//! Beside a near-tangent crossing corner the curve bends tightly (a hairpin, a hyperbola's
//! tip, radii of `1e-4` and less) and the surfaces part slowly, so the parametric Krawczyk
//! test of a span there fails: its inverse Jacobian grows as one over the sine of the
//! surfaces' angle. Each surface on its own is a well-conditioned graph over the corner's
//! plane, though, and the curve is where the two heights `h_A`, `h_B` are equal.
//!
//! About a point of the span (its first vertex, on both surfaces), each net's height is read
//! from the polynomial of each quadrant about the corner a point within reach may lie in
//! (continued past the quadrant where the point lies beyond it): the polynomial's point and
//! first partials at the vertex's parameters, enclosed, give the height `z0` at the plane
//! point `x0` and its gradient `g`; over a uv box `B` about the vertex that holds the
//! preimage of every plane point the test reads (proved: `rho K <= R`, `K` a bound on the
//! inverse of the map's Jacobian over `B`, `rho` the farthest point read from `x0`, `R`
//! the box's radius), the height's Hessian `H` is enclosed. Then
//! `h(x) = z0 + g.(x - x0) + (x - x0)^T H (x - x0) / 2` for some `H` in the enclosure, an
//! enclosed remainder.
//!
//! With the span's plane hull in coordinates along and across its chord, `f = h_A - h_B`
//! is read with a strict sign along two lines across the chord's direction, one each side
//! of the hull, opposite on the two, for every pair of the quadrants a point of a line may
//! lie in (the nets are graphs over the plane within the reach, as the corner's bounds read
//! them, and each polynomial's map is one to one over `B`, its Jacobian there invertible):
//! a quadrant whose polynomial's preimage of the line's piece lies (enclosed by the
//! inverse of the Jacobian over `B`) wholly outside its quadrant is not the surface there.
//! The heights are continuous (the nets are C0 across their knot lines), so every segment
//! across between the two lines holds a zero of `f`: the plane point of an intersection
//! point. A point of the span then lies within its residual, the hull's width across, the
//! lines' offset and the heights' slope of one.

use scx_num::certified::gamma;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::patch::Patch;

use super::super::super::net::up;
use super::super::height_hessian_of;
use super::{Corner, Net, len3};

/// The most pieces a bracket splits a span's along range into ([`Corner::bracket`]).
const BRACKET_PIECES: usize = 256;

/// One quadrant's height about a vertex (module docs).
#[derive(Clone, Copy, Debug)]
struct Model {
    /// The quadrant's sides about the net's corner, `u` then `v`.
    sides: [Approach; 2],
    /// The net's corner.
    c: Point2,
    /// The vertex's parameters.
    uv0: Point2,
    x0: [Ivl; 2],
    z0: Ivl,
    g: [Ivl; 2],
    h: [Ivl; 3],
    /// The inverse of the plane map's Jacobian over the box, `d uv = inv d x`.
    inv: [[Ivl; 2]; 2],
}

/// The inverse of the 2 x 2 interval matrix `m`, entry by entry from its adjugate (it holds
/// the inverse of every matrix in `m`); `None` where the determinant may be zero.
fn inv2(m: [[Ivl; 2]; 2]) -> Option<[[Ivl; 2]; 2]> {
    let [[a, b], [c, d]] = m;
    let det = a * d - b * c;
    if !(det.lo > 0.0 || det.hi < 0.0) {
        return None;
    }
    let neg = |x: Ivl| Ivl::new(-x.hi, -x.lo);
    Some([[d / det, neg(b) / det], [neg(c) / det, a / det]])
}

impl Model {
    /// The quadrant `sides` of `net`'s height about the parameters `uv0`, with the preimage
    /// of every plane point within `rho` of its `x0` proved inside its box (module docs).
    fn new(
        net: &Net<'_>,
        sides: [Approach; 2],
        uv0: Point2,
        point: Point3,
        frame: [Vec3; 3],
        rho: f64,
    ) -> Option<Self> {
        let [e1, e2, n] = frame;
        let iv = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
        let (e1, e2, n) = (iv(e1), iv(e2), iv(n));
        let patch = Patch::at_from(net.s, net.c, sides)?;
        let at = patch.jet(Ivl::from(uv0.x), Ivl::from(uv0.y))?;
        let d = at.p - iv(point.to_vec());
        let x0 = [d.dot(e1), d.dot(e2)];
        let z0 = d.dot(n);
        // `d x = A d uv`, `A = [[Su.e1, Sv.e1], [Su.e2, Sv.e2]]`; `d z = [Su.n, Sv.n] d uv`.
        let jac =
            |su: Vec3<Ivl>, sv: Vec3<Ivl>| [[su.dot(e1), sv.dot(e1)], [su.dot(e2), sv.dot(e2)]];
        let i0 = inv2(jac(at.su, at.sv))?;
        let (zu, zv) = (at.su.dot(n), at.sv.dot(n));
        // `g = A^-T [Su.n, Sv.n]`.
        let g = [zu * i0[0][0] + zv * i0[1][0], zu * i0[0][1] + zv * i0[1][1]];
        // The box: twice the radius the inverse at the vertex asks for the farthest point,
        // proved below with the inverse over the box.
        let frob = |m: [[Ivl; 2]; 2]| {
            up(len3(
                len3(m[0][0].mag(), m[0][1].mag(), 0.0),
                len3(m[1][0].mag(), m[1][1].mag(), 0.0),
                0.0,
            ))
        };
        let r = up(2.0 * rho * frob(i0));
        if !(r.is_finite() && r > 0.0) {
            return None;
        }
        let bx = [
            Ivl::checked(uv0.x - r, uv0.x + r),
            Ivl::checked(uv0.y - r, uv0.y + r),
        ];
        // No knot line of the net crosses the box but the corner's own (each quadrant's
        // polynomial is the net only in its quadrant; past a domain end the end piece is
        // continued, as the jets read it).
        let Surface::Nurbs(nb) = net.s else {
            return None;
        };
        for (axis, t, c) in [
            (ParamAxis::U, bx[0], net.c.x),
            (ParamAxis::V, bx[1], net.c.y),
        ] {
            let kv = nb.knot_vector(axis);
            let dm = kv.domain();
            if kv
                .breakpoints()
                .any(|(k, _)| k != c && k > dm.min() && k < dm.max() && t.lo <= k && k <= t.hi)
            {
                return None;
            }
        }
        let over = patch.jet(bx[0], bx[1])?;
        let inv = inv2(jac(over.su, over.sv))?;
        let need = up(rho * frob(inv));
        if need.is_nan() || need > r {
            return None;
        }
        let h = height_hessian_of(&over, frame)?;
        Some(Self {
            sides,
            c: net.c,
            uv0,
            x0,
            z0,
            g,
            h,
            inv,
        })
    }

    /// The quadrant's polynomial is not the net anywhere along the plane segment `m + t hv`
    /// (`t` in [-1, 1]): its preimage there, enclosed, lies wholly outside its quadrant.
    fn excluded(&self, m: Vec2, hv: Vec2) -> bool {
        let t = Ivl::new(-1.0, 1.0);
        let dx = [
            Ivl::from(m.x) - self.x0[0] + Ivl::from(hv.x) * t,
            Ivl::from(m.y) - self.x0[1] + Ivl::from(hv.y) * t,
        ];
        let du = self.inv[0][0] * dx[0] + self.inv[0][1] * dx[1];
        let dv = self.inv[1][0] * dx[0] + self.inv[1][1] * dx[1];
        let (u, v) = (Ivl::from(self.uv0.x) + du, Ivl::from(self.uv0.y) + dv);
        let out = |x: Ivl, c: f64, side: Approach| match side {
            Approach::Below => x.lo > c,
            Approach::Above => x.hi < c,
        };
        out(u, self.c.x, self.sides[0]) || out(v, self.c.y, self.sides[1])
    }

    /// The height over the segment `m + t hv` (`t` in [-1, 1]) about `m`: its value at
    /// `m`, its slope in `t` and its curvature term, each enclosed.
    fn along(&self, m: Vec2, hv: Vec2) -> [Ivl; 3] {
        let dm = [Ivl::from(m.x) - self.x0[0], Ivl::from(m.y) - self.x0[1]];
        let hh = [Ivl::from(hv.x), Ivl::from(hv.y)];
        let h = self.h;
        let form = |a: [Ivl; 2], b: [Ivl; 2]| {
            h[0] * a[0] * b[0] + h[1] * (a[0] * b[1] + a[1] * b[0]) + h[2] * a[1] * b[1]
        };
        let half = Ivl::from(0.5);
        [
            self.z0 + self.g[0] * dm[0] + self.g[1] * dm[1] + half * form(dm, dm),
            self.g[0] * hh[0] + self.g[1] * hh[1] + form(dm, hh),
            half * form(hh, hh),
        ]
    }

    /// A bound on the height's slope within `rho` of `x0`.
    fn slope(&self, rho: f64) -> f64 {
        let hm = self.h.iter().fold(0.0_f64, |m, x| m.max(x.mag()));
        up(len3(self.g[0].mag(), self.g[1].mag(), 0.0) + 2.0 * hm * rho)
    }
}

/// The four quadrants' sides.
const SIDES: [[Approach; 2]; 4] = super::SIDES;

impl Corner<'_> {
    /// A bound on the distance from every point of a span to the intersection, by sign
    /// changes of the height difference across it (module docs); `None` where it is not
    /// proved within `room`. `hull`: the span's Bézier points, which hull it; `uv`: its first
    /// vertex's parameters on each surface; `on`: its proved residual on each surface (each
    /// point lies within it of a point of that surface); `reach`: the radius about the
    /// corner the proof may read.
    pub(crate) fn bracket(
        &self,
        hull: &[Point3; 4],
        uv: [Point2; 2],
        on: [f64; 2],
        room: f64,
        reach: f64,
    ) -> Option<f64> {
        let [e1, e2, _] = self.frame;
        let x = hull.map(|p| {
            let d = p - self.point;
            Vec2::new(d.dot(e1), d.dot(e2))
        });
        let far = x.iter().fold(0.0_f64, |r, v| r.max(v.length()));
        if !(far + room <= reach && room > 0.0) {
            return None;
        }
        let [x0, .., x3] = x;
        let a = (x3 - x0).normalized()?.as_vec();
        let c = Vec2::new(-a.y, a.x);
        let (mut a0, mut a1, mut g0, mut g1) = (
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        );
        for v in x {
            let (s, t) = (v.dot(a), v.dot(c));
            (a0, a1, g0, g1) = (a0.min(s), a1.max(s), g0.min(t), g1.max(t));
        }
        let on = on[0].max(0.0).min(on[1].max(0.0));
        // The rounding of the plane coordinates, a few ulps of the point's size.
        let pad = gamma(16) * (self.point.max_dimension() + far);
        // Every plane point read lies within `rho` of the span's first point: the hull's
        // reach from it and `room` across.
        let rho = up(x.iter().fold(0.0_f64, |r, v| r.max((*v - x0).length())) + room + pad);
        // A model of every quadrant of each net: a point read lies in one of them, whose
        // polynomial is the net there.
        let [na, nb] = &self.nets;
        let [ua, ub] = uv;
        let models: [Option<Vec<Model>>; 2] = [(na, ua), (nb, ub)].map(|(net, at)| {
            SIDES
                .iter()
                .map(|&sides| Model::new(net, sides, at, self.point, self.frame, rho))
                .collect()
        });
        let [Some(ma), Some(mb)] = &models else {
            return None;
        };
        let slope = models
            .iter()
            .flatten()
            .flatten()
            .fold(0.0_f64, |s, m| s.max(m.slope(rho)));
        // A point `s` of the span lies within `on` of a point `q` of a surface, whose plane
        // point lies within `on` of `s`'s; `s`'s lies within `D = (g1 - g0) + d + pad` of a
        // zero `x*` of `f` (below), the plane point of an intersection point `p`. So
        // `|s - p| <= on + (1 + slope) (on + D)`, which `d` takes up to `room`.
        let most = (room - on) / (1.0 + slope) - on - (g1 - g0) - pad;
        // The lines go as far out as twice the span's farthest offset from the curve the
        // models estimate (the Krawczyk test's widening of its estimate, twice): further out
        // they may meet a neighbouring strand of the curve; at most as far as `room` allows.
        let [b0, b1, b2, b3] = x;
        let off = [b0, (b0 + (b1 + b2) * 3.0 + b3) * 0.125, b3]
            .iter()
            .map(|&p| offset(p, c, ma, mb))
            .try_fold(0.0_f64, |m, o| Some(m.max(o?)))?;
        let d = most.min(up(2.0 * off + pad));
        if !(d > 0.0 && d.is_finite()) {
            return None;
        }
        let at = |s: f64, t: f64| a * s + c * t;
        let (lo, hi) = (g0 - d, g1 + d);
        // Every segment across from `lo` to `hi` changes the sign of `f` along it: the two
        // lines' pieces are read with opposite strict signs, split in halves (an adaptive
        // subdivision, its bound the sign test) up to `BRACKET_PIECES`.
        let mut stack = vec![(a0, a1)];
        let mut made = 1;
        while let Some((s0, s1)) = stack.pop() {
            let below = sign_on([at(s0, lo), at(s1, lo)], ma, mb);
            let above = sign_on([at(s0, hi), at(s1, hi)], ma, mb);
            if matches!((below, above), (Some(p), Some(q)) if p * q < 0.0) {
                continue;
            }
            let m = 0.5 * (s0 + s1);
            if made >= BRACKET_PIECES || !(s0 < m && m < s1) {
                return None;
            }
            stack.push((m, s1));
            stack.push((s0, m));
            made += 1;
        }
        let dist = up(on + up((1.0 + slope) * up(on + up(g1 - g0 + d + pad))));
        dist.is_finite().then_some(dist)
    }
}

/// The distance across (along `c`) from the plane point `p` to the curve, estimated from
/// the models' middles by Newton's steps on `f` across, each from the pair of quadrants not
/// excluded where it starts (the heights turn across a knot line), widened by the reach of
/// `f`'s enclosure there: where to put the brackets' lines, not a bound.
fn offset(p: Vec2, c: Vec2, ma: &[Model], mb: &[Model]) -> Option<f64> {
    let zero = Vec2::new(0.0, 0.0);
    let mut t = 0.0_f64;
    let mut width = 0.0_f64;
    for _ in 0..OFFSET_STEPS {
        let q = p + c * t;
        let pick = |ms: &[Model]| ms.iter().find(|m| !m.excluded(q, zero)).copied();
        let (a, b) = (pick(ma)?, pick(mb)?);
        let [fa, sa, _] = a.along(q, c);
        let [fb, sb, _] = b.along(q, c);
        let (f, s) = (fa - fb, (sa - sb).mid());
        width = (f.hi - f.lo) / s.abs();
        let step = f.mid() / s;
        if !step.is_finite() {
            return None;
        }
        t -= step;
        if step.abs() <= width {
            break;
        }
    }
    let o = t.abs() + width;
    o.is_finite().then_some(o)
}

/// The most Newton steps [`offset`] takes.
const OFFSET_STEPS: usize = 8;

/// The strict sign of `f` over the plane segment from `p` to `q` for every pair of models
/// of the two nets (one per quadrant) not excluded there; `None` where it is not proved.
fn sign_on([p, q]: [Vec2; 2], ma: &[Model], mb: &[Model]) -> Option<f64> {
    let m = (p + q) * 0.5;
    let hv = (q - p) * 0.5;
    let live = |ms: &[Model]| -> Option<Vec<[Ivl; 3]>> {
        let out: Vec<[Ivl; 3]> = ms
            .iter()
            .filter(|md| !md.excluded(m, hv))
            .map(|md| md.along(m, hv))
            .collect();
        (!out.is_empty()).then_some(out)
    };
    let (fa, fb) = (live(ma)?, live(mb)?);
    let t = Ivl::new(-1.0, 1.0);
    let tt = Ivl::new(0.0, 1.0);
    let mut sign = 0.0_f64;
    for a in &fa {
        for b in &fb {
            let f = (a[0] - b[0]) + (a[1] - b[1]) * t + (a[2] - b[2]) * tt;
            let here = if f.lo > 0.0 {
                1.0
            } else if f.hi < 0.0 {
                -1.0
            } else {
                return None;
            };
            if sign != 0.0 && here != sign {
                return None;
            }
            sign = here;
        }
    }
    (sign != 0.0).then_some(sign)
}
