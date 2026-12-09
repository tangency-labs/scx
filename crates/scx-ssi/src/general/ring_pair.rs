// Written for solidcorex. Apache-2.0.
//! Two ring tori of one size, axes parallel, centres level and apart by `2 c` with
//! `r < c < R - r` (PF2205: a torus and its translate square to its axis, as a sweep makes
//! them): the curves in closed form, split at their tangent nodes.
//!
//! # The closed form
//!
//! In axes at the centres' midpoint, `X` towards the second centre and `Z` along the first
//! torus's axis, a point of the first torus at its tube angle `v` has `Z = r sin v` and
//! `rho_a = R + r cos v` (its distance from that axis). On the second, `Z = r sin v_b`, so
//! `v_b = v` (`rho_b = rho_a`, the family `P`) or `v_b = pi - v` (`rho_b = R - r cos v`, the
//! family `M`), and `(X + c)^2 - (X - c)^2 = rho_a^2 - rho_b^2` gives `X = k cos v`, `k = 0` on
//! `P` and `k = R r / c` on `M`. Then `Y^2 = rho_a^2 - (X + c)^2 = F`,
//! `F = (R - c + (r - k) t)(R + c + (r + k) t)`, `t = cos v`. Both factors are linear in `t`;
//! for `r < c < R - r` their least values over `t` in `[-1, 1]` are `R - c - r` and
//! `R + c - r` on `P`, and `(R - c)(c - r) / c` and `(R + c)(c - r) / c` on `M`, all
//! positive. So each family is two loops (`Y = sigma sqrt F`, `sigma = +-1`), each smooth in
//! `v` over a whole turn. The families meet only where `k cos v = 0`: at `v = +- pi / 2`,
//! `(0, +- sqrt(R^2 - c^2), +- r)`, on both tori's top and bottom circles, where both normals
//! are along the axes. Those are the four tangent nodes; each loop passes two, and elsewhere
//! the curves cross (the normals' `X` parts differ). Each piece runs node to node over a half
//! turn of `v` on one family and one `sigma`.
//!
//! # Bounds
//!
//! A chord over `dv` leaves its curve by at most `|p''| dv^2 / 8`, where
//! `p = (k cos v, Y(v), r sin v)`: `|p''| <= k |cos v| + r |sin v| + |Y''|`, and from
//! `Y^2 = F`, `|Y''| <= |F_vv| / (2 sqrt F) + F_v^2 / (4 F^(3/2))` with `F_v = -F_t sin v`,
//! `F_vv = F_tt sin^2 v - F_t cos v`, `F_t = (r - k) f_2 + (r + k) f_1` and
//! `F_tt = 2 (r - k)(r + k)` (`f_1`, `f_2` the factors). Over a span these are enclosed from
//! the range of `cos v` and `|sin v|` (`Ring::curvature`), so the bound is proved and tight
//! where `F` is small. The form is taken only where the radii are equal, the axes parallel
//! and the centres level exactly in the frames' numbers (a sweep's copies are): otherwise
//! the curves are not these, and the general method answers.

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, Torus};

use super::Traced;
use super::closed_walk::{Bounds, Pt, RunPt, Seg, Walk, Way, traced, wrap, zip2, zip3};
use super::net::up;
use crate::SsiError;

use core::f64::consts::{PI, TAU};

/// One torus's own axes, as its STEP angles read them.
struct Axes<'s> {
    torus: &'s Torus,
    o: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
}

impl<'s> Axes<'s> {
    fn of(torus: &'s Torus) -> Self {
        let f = torus.frame();
        Self {
            torus,
            o: f.origin(),
            x: *f.x(),
            y: *f.y(),
            z: *f.z() * torus.sense().sign(),
        }
    }

    /// `p`'s STEP angles on the torus.
    fn steps(&self, p: &Point3, big: f64) -> [f64; 2] {
        let l = *p - self.o;
        let (x, y, h) = (l.dot(self.x), l.dot(self.y), l.dot(self.z));
        let rp = fmath::hypot(x, y);
        [fmath::atan2(y, x), fmath::atan2(h, rp - big)]
    }

    /// The torus's normal at `p` (its length from the tube's centre circle, sign free).
    fn normal(&self, p: &Point3, big: f64) -> Vec3 {
        let l = *p - self.o;
        let (x, y, h) = (l.dot(self.x), l.dot(self.y), l.dot(self.z));
        let rp = fmath::hypot(x, y);
        if rp == 0.0 {
            return self.z * h;
        }
        (self.x * x + self.y * y) * ((rp - big) / rp) + self.z * h
    }

    /// `p`'s distance to the torus, as computed.
    fn distance(&self, p: &Point3, big: f64, small: f64) -> f64 {
        let l = *p - self.o;
        let (x, y, h) = (l.dot(self.x), l.dot(self.y), l.dot(self.z));
        (fmath::hypot(fmath::hypot(x, y) - big, h) - small).abs()
    }
}

/// The pair, in the axes at the centres' midpoint (module docs).
struct Ring<'s> {
    a: Axes<'s>,
    b: Axes<'s>,
    m: Point3,
    ex: Vec3,
    ey: Vec3,
    ez: Vec3,
    big: f64,
    small: f64,
    c: f64,
    /// `R r / c`, family `M`'s `k`.
    k: f64,
    /// The rounding of `c`, and of `k`.
    e_c: f64,
    e_k: f64,
    /// The bounds of `|S_uu|`, `|S_uv|`, `|S_vv|` of each torus's uv.
    d2: [[f64; 3]; 2],
    bar: f64,
    nodes: Vec<Pt>,
}

impl<'s> Ring<'s> {
    fn of(a: &'s Surface, b: &'s Surface) -> Option<Self> {
        let (Surface::Torus(ta), Surface::Torus(tb)) = (a, b) else {
            return None;
        };
        let (big, small) = (ta.major().mm(), ta.minor().mm());
        // One size, exactly: other radii make other curves.
        if tb.major().mm() != big || tb.minor().mm() != small {
            return None;
        }
        let (aa, ab) = (Axes::of(ta), Axes::of(tb));
        let za = *ta.frame().z();
        let zb = *tb.frame().z();
        let o = ab.o - aa.o;
        // Parallel axes and level centres, exactly.
        if za.cross(zb).length() != 0.0 || o.dot(za) != 0.0 {
            return None;
        }
        let d = o.length();
        let c = 0.5 * d;
        // `r < c < R - r`, with room for `c`'s rounding: both families' factors stay
        // positive (module docs).
        let eps = f64::EPSILON;
        let e_c = up(4.0 * eps * (o.x.abs() + o.y.abs() + o.z.abs()) + 2.0 * eps * c);
        if !(c - e_c > small && c + e_c < big - small) {
            return None;
        }
        let ex = o.normalized()?.as_vec();
        let ez = za;
        let ey = ez.cross(ex);
        let k = big * small / c;
        let e_k = up(4.0 * eps * k + k * e_c / (c - e_c));
        Some(Self {
            a: aa,
            b: ab,
            m: ta.frame().origin() + o * 0.5,
            ex,
            ey,
            ez,
            big,
            small,
            c,
            k,
            e_c,
            e_k,
            d2: [ta.second_partials_most(), tb.second_partials_most()],
            bar: 0.0,
            nodes: Vec::new(),
        })
    }

    /// Family `way.s`'s `k`: `M` for `s < 0`, else `P` (a node's `s = 0` is on both, at
    /// `X = 0`).
    fn k_of(&self, way: Way) -> f64 {
        if way.s < 0.0 { self.k } else { 0.0 }
    }

    /// A bound on `|p''(v)|` along family `way.s` over the span of `v` from `v0` to `v1`
    /// (module docs, "Bounds"), from the ranges of `cos v` and `|sin v|` there; infinite
    /// where `F` may reach zero.
    fn curvature(&self, way: Way, v0: f64, v1: f64) -> f64 {
        let eps = f64::EPSILON;
        let k = self.k_of(way);
        let (r, big) = (self.small, self.big);
        let (lo, hi) = (v0.min(v1), v0.max(v1));
        if hi - lo >= PI {
            return f64::INFINITY;
        }
        // the ranges of `cos v` and `|sin v|`, widened by their rounding
        let (s0, c0) = fmath::sin_cos(lo);
        let (s1, c1) = fmath::sin_cos(hi);
        let has = |at: f64| {
            // whether `at + 2 pi n` is within `[lo, hi]`
            let n = ((lo - at) / TAU).ceil();
            at + n * TAU <= hi
        };
        let w = 4.0 * eps;
        let t_hi = if has(0.0) { 1.0 } else { c0.max(c1) + w };
        let t_lo = if has(PI) { -1.0 } else { c0.min(c1) - w };
        let s_hi = if has(0.5 * PI) || has(-0.5 * PI) {
            1.0
        } else {
            s0.abs().max(s1.abs()) + w
        };
        let c_hi = t_lo.abs().max(t_hi.abs()).min(1.0);
        let s_hi = s_hi.min(1.0);
        // the factors' ranges, each linear in `t`, rounded outwards
        let (b1, b2) = (r - k, r + k);
        let e_b = up(2.0 * eps * (r + k) + self.e_k);
        let lin = |base: f64, e_base: f64, b: f64| {
            let (x, y) = (base + b * t_lo, base + b * t_hi);
            let e = up(e_base + e_b + 4.0 * eps * (base.abs() + b.abs()));
            (x.min(y) - e, x.max(y) + e)
        };
        let e_base = up(self.e_c + 2.0 * eps * (big + self.c));
        let (f1_lo, f1_hi) = lin(big - self.c, e_base, b1);
        let (f2_lo, f2_hi) = lin(big + self.c, e_base, b2);
        if !(f1_lo > 0.0 && f2_lo > 0.0) {
            return f64::INFINITY;
        }
        let f_min = f1_lo * f2_lo * (1.0 - 8.0 * eps);
        let ft = up((b1.abs() + e_b) * f2_hi + (b2.abs() + e_b) * f1_hi);
        let ftt = up(2.0 * (b1.abs() + e_b) * (b2.abs() + e_b));
        let fv = up(ft * s_hi);
        let fvv = up(ftt * s_hi * s_hi + ft * c_hi);
        let root = f_min.sqrt() * (1.0 - 2.0 * eps);
        let yy = up(fvv / (2.0 * root) + fv * fv / (4.0 * f_min * root));
        up((k + self.e_k) * c_hi + r * s_hi + yy)
    }

    /// The closed form at the first torus's tube angle `v`, on the curve `way`: `way.sigma`
    /// the sign of `Y`, `way.s` the family (module docs).
    fn point(&self, v: f64, way: Way) -> Pt {
        let eps = f64::EPSILON;
        let (big, small, c) = (self.big, self.small, self.c);
        let k = self.k_of(way);
        let e_k = if way.s < 0.0 { self.e_k } else { 0.0 };
        let (sv, cv) = fmath::sin_cos(v);
        let x = k * cv;
        let (f1, f2) = (big - c + (small - k) * cv, big + c + (small + k) * cv);
        let ff = f1 * f2;
        let y = way.sigma * ff.max(0.0).sqrt();
        let z = small * sv;
        let p = self.m + self.ex * x + self.ey * y + self.ez * z;
        // The forward error of `Y`: each factor to `c`'s and `k`'s rounding and its own few
        // units, `F` to their cross terms and its rounding, the root to `dF / |Y|` or
        // `sqrt(dF)`; `X` to `k`'s; the placement adds its own rounding.
        let e_f = up(self.e_c + e_k + 4.0 * eps * (big + c + small + k));
        let df = up(f1.abs() * e_f + f2.abs() * e_f + e_f * e_f + 2.0 * eps * ff.abs());
        let root = if y == 0.0 {
            df.sqrt()
        } else {
            df.sqrt().min(df / y.abs())
        };
        let reach = [p.x, p.y, p.z, self.m.x, self.m.y, self.m.z, big + small + c]
            .iter()
            .fold(1.0_f64, |m, q| m.max(q.abs()));
        let fe = up(root * (1.0 + 4.0 * eps) + e_k + 16.0 * eps * reach);
        let res = up(self
            .a
            .distance(&p, big, small)
            .max(self.b.distance(&p, big, small))
            + 64.0 * eps * reach);
        Pt {
            t: v,
            way,
            w: y,
            p,
            st: self.a.steps(&p, big),
            sk: self.b.steps(&p, big),
            res,
            off: x,
            fe,
        }
    }
}

impl Walk for Ring<'_> {
    fn at(&self, t: f64, way: Way) -> Pt {
        self.point(t, way)
    }

    // A node's way is on both families: the piece's is the other end's.
    fn way(&self, a: &Pt, b: &Pt) -> Way {
        if a.way.s == 0.0 { b.way } else { a.way }
    }

    fn uvs(&self, a: &Pt) -> [Point2; 2] {
        [
            self.a.torus.from_step(Point2::new(a.st[0], a.st[1])),
            self.b.torus.from_step(Point2::new(a.sk[0], a.sk[1])),
        ]
    }

    fn periods(&self) -> [[f64; 2]; 2] {
        [[1.0, 1.0], [1.0, 1.0]]
    }

    fn span(&self, a: &Pt, b: &Pt) -> Bounds {
        let (ua, ub) = (self.uvs(a), self.uvs(b));
        let on = zip3(
            ua,
            ub,
            zip2(self.periods(), self.d2, |q, d| (q, d)),
            |x, y, (q, [muu, muv, mvv])| {
                let (du, dv) = (wrap(y.x - x.x, q[0]).abs(), wrap(y.y - x.y, q[1]).abs());
                let bend = up(muu * du * du + 2.0 * muv * du * dv + mvv * dv * dv);
                up(0.125 * bend + a.res.max(b.res))
            },
        );
        let near = on[0].max(on[1]);
        let mut to = f64::INFINITY;
        // a chord by a node stays within its ends' reach of it
        for n in &self.nodes {
            let r = (a.p - n.p).length().max((b.p - n.p).length());
            to = to.min(up(near + r + n.fe));
        }
        // the chord leaves its smooth curve by at most `|p''| dv^2 / 8` (module docs)
        let dv = wrap(b.t - a.t, TAU);
        let curv = self.curvature(self.way(a, b), a.t, a.t + dv);
        if curv.is_finite() {
            to = to.min(up(near + 0.125 * curv * dv * dv + a.fe.max(b.fe)));
        }
        Bounds { on, to }
    }

    fn bar(&self) -> f64 {
        self.bar
    }

    // Each span a cubic along the normals' cross product (PF2246): a chord's sag put a
    // branch's crossing with a third surface (the slid meridian's cylinder, tangent to the
    // first torus along that meridian) past coincidence of the meridian, leaving the boolean
    // a span it could not decide.
    // perf: the cubic spans (their tangents, bulge-lifted bounds and the finer stretch they
    // allow) cost the ring-pair SSI about 2.0x (scx-ssi tests/ring_pair 18.1G -> 36.8G and
    // 13.0G -> 27.0G instructions); SD276.
    fn normals(&self, p: &Pt) -> [Vec3; 2] {
        [self.a.normal(&p.p, self.big), self.b.normal(&p.p, self.big)]
    }

    fn base(&self) -> f64 {
        0.0
    }

    fn swapped(&self) -> bool {
        false
    }

    // every curve is a crossing; the nodes are where they touch
    fn contact(&self, _: &[RunPt]) -> bool {
        false
    }
}

/// Whether the pair is this module's: two ring tori of one size on parallel axes, centres
/// level and `r < c < R - r` apart (module docs). Decided from the surfaces alone.
pub(super) fn tangent(a: &Surface, b: &Surface) -> bool {
    Ring::of(a, b).is_some()
}

/// Where two ring tori of one size on parallel axes meet within the extents (module docs);
/// `None` for any other pair, or where a span cannot meet `bar` (the general method answers
/// then).
pub(super) fn closed(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    bar: f64,
) -> Result<Option<Traced>, SsiError> {
    let Some(mut ring) = Ring::of(a, b) else {
        return Ok(None);
    };
    ring.bar = bar;
    let half = 0.5 * PI;
    // the nodes: `(sigma, top)` at `v = pi / 2`, `(sigma, bottom)` at `-pi / 2`
    let mut nodes = Vec::new();
    let mut cuts = Vec::new();
    for sigma in [1.0, -1.0] {
        let top = nodes.len();
        nodes.push(ring.point(half, Way { sigma, s: 0.0 }));
        nodes.push(ring.point(-half, Way { sigma, s: 0.0 }));
        for s in [1.0, -1.0] {
            let way = Way { sigma, s };
            let seg = |d0: f64, d1: f64| Seg {
                side: 1.0,
                way,
                d0,
                d1,
            };
            cuts.push((vec![seg(-half, half)], Some([top + 1, top])));
            cuts.push((vec![seg(half, PI + half)], Some([top, top + 1])));
        }
    }
    ring.nodes.clone_from(&nodes);
    traced(&ring, cuts, &nodes, &[], [ae, be], [a, b])
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    fn ring(o: [f64; 3], z: [f64; 3], big: f64, small: f64) -> Surface {
        let f = Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(z[0], z[1], z[2]),
            Vec3::new(z[2], 0.0, -z[0]),
        )
        .unwrap();
        Surface::Torus(
            Torus::new(
                f,
                Length::from_mm(big),
                Length::from_mm(small),
                Sense::Forward,
            )
            .unwrap(),
        )
    }

    /// Only one size, parallel axes, level centres and `r < c < R - r` are the form's.
    #[test]
    fn the_form_is_taken_exactly() {
        let a = ring([0.0; 3], [0.0, 0.0, 1.0], 10.0, 2.0);
        let of = |o: [f64; 3], z: [f64; 3], big: f64, small: f64| {
            Ring::of(&a, &ring(o, z, big, small)).is_some()
        };
        assert!(of([5.0, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 2.0));
        assert!(of([0.0, -15.0, 0.0], [0.0, 0.0, -1.0], 10.0, 2.0));
        // another size
        assert!(!of([5.0, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 2.5));
        // raised, or tilted
        assert!(!of([5.0, 0.0, 1e-9], [0.0, 0.0, 1.0], 10.0, 2.0));
        assert!(!of([5.0, 0.0, 0.0], [1e-9, 0.0, 1.0], 10.0, 2.0));
        // `c <= r` (family `M` turns) or `c >= R - r` (family `P` turns)
        assert!(!of([4.0, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 2.0));
        assert!(!of([16.0, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 2.0));
        // the same torus
        assert!(!of([0.0; 3], [0.0, 0.0, 1.0], 10.0, 2.0));
    }

    /// The span curvature bound holds against `p''` by second differences over each family.
    #[test]
    fn curvature_bounds_the_curves() {
        let a = ring([0.0; 3], [0.0, 0.0, 1.0], 10.0, 2.0);
        let b = ring([5.0, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 2.0);
        let r = Ring::of(&a, &b).unwrap();
        for s in [1.0, -1.0] {
            let way = Way { sigma: 1.0, s };
            for i in 0..64 {
                let v0 = -0.5 * PI + PI * f64::from(i) / 64.0;
                let v1 = v0 + PI / 64.0;
                let bound = r.curvature(way, v0, v1);
                let h = 1e-4;
                for j in 1..8 {
                    let v = v0 + (v1 - v0) * f64::from(j) / 8.0;
                    let (p0, p1, p2) = (
                        r.point(v - h, way).p,
                        r.point(v, way).p,
                        r.point(v + h, way).p,
                    );
                    let dd = ((p0 - p1) + (p2 - p1)).length() / (h * h);
                    assert!(dd <= bound * 1.001, "{s} {v}: {dd} > {bound}");
                }
            }
        }
    }
}
