// Written for solidcorex. Apache-2.0.
//! Two ring tori of one size, axes parallel, centres level and apart by `2 c` with
//! `c < R - r` and `c` not `r` (PF2205, PF8279: a torus and its translate square to its axis, as
//! a sweep makes them): the curves in closed form, split at their tangent nodes.
//!
//! # The closed form
//!
//! In axes at the centres' midpoint, `X` towards the second centre and `Z` along the first
//! torus's axis, a point of the first torus at its tube angle `v` has `Z = r sin v` and
//! `rho_a = R + r cos v` (its distance from that axis). On the second, `Z = r sin v_b`, so
//! `v_b = v` (`rho_b = rho_a`, the family `P`) or `v_b = pi - v` (`rho_b = R - r cos v`, the
//! family `M`), and `(X + c)^2 - (X - c)^2 = rho_a^2 - rho_b^2` gives `X = k cos v`, `k = 0` on
//! `P` and `k = R r / c` on `M`. Then `Y^2 = rho_a^2 - (X + c)^2 = F`,
//! `F = (R - c + (r - k) t)(R + c + (r + k) t)`, `t = cos v`. Both factors are linear in `t`.
//!
//! **Apart by more than the tube is thick**, `r < c < R - r`: their least values over `t` in
//! `[-1, 1]` are `R - c - r` and `R + c - r` on `P`, and `(R - c)(c - r) / c` and
//! `(R + c)(c - r) / c` on `M`, all positive. So each family is two loops (`Y = sigma sqrt F`, `sigma = +-1`), each smooth in
//! `v` over a whole turn. The families meet only where `k cos v = 0`: at `v = +- pi / 2`,
//! `(0, +- sqrt(R^2 - c^2), +- r)`, on both tori's top and bottom circles, where both normals
//! are along the axes. Those are the four tangent nodes; each loop passes two, and elsewhere
//! the curves cross (the normals' `X` parts differ). Each piece runs node to node over a half
//! turn of `v` on one family and one `sigma`.
//!
//! **Apart by less**, `c < r` (PF8279: a ring slid a hundredth of its size). `P` is as above. On
//! `M`, `k t` is `R r t / c`, and `F = (R^2 - c^2)(1 - (r t / c)^2)`: `v` stays near the top or
//! the bottom circle, `|cos v| <= c / r`. With `r t / c = cos w`, `M` is
//!
//! ```text
//! X = R cos w,  Y = sqrt(R^2 - c^2) sin w,  Z = +- sqrt(r^2 - c^2 cos^2 w)
//! ```
//!
//! (seen along the axes, the ellipse whose foci are the two centres: `rho_a + rho_b = 2 R`), two
//! loops, one over the top circles and one under the bottom ones, each smooth in `w` over a whole
//! turn. They meet `P` in the same four nodes, at `w = +- pi / 2`, and nothing else does. A walk
//! of `M` is by `w`, with `sigma` the sign of `Z`.
//!
//! At `c = r` the two loops of `M` touch, at `(+- R, 0, 0)`, and at `c = R - r` those of `P`; the
//! form is taken where they stand clear of that by more than the bar ([`Ring::of`]).
//!
//! # Bounds
//!
//! A chord over `dv` leaves its curve by at most `|p''| dv^2 / 8`, where
//! `p = (k cos v, Y(v), r sin v)`: `|p''| <= k |cos v| + r |sin v| + |Y''|`, and from
//! `Y^2 = F`, `|Y''| <= |F_vv| / (2 sqrt F) + F_v^2 / (4 F^(3/2))` with `F_v = -F_t sin v`,
//! `F_vv = F_tt sin^2 v - F_t cos v`, `F_t = (r - k) f_2 + (r + k) f_1` and
//! `F_tt = 2 (r - k)(r + k)` (`f_1`, `f_2` the factors). Over a span these are enclosed from
//! the range of `cos v` and `|sin v|` (`Ring::curvature`), so the bound is proved and tight
//! where `F` is small. On the short slide's `M`, `X` and `Y` turn on an ellipse, so their second
//! derivative is at most `R`, and `Z^2 = G = r^2 - c^2 cos^2 w` gives
//! `|Z''| <= |G''| / (2 sqrt G) + G'^2 / (4 G^(3/2))` with `|G'| <= c^2`, `|G''| <= 2 c^2`. The
//! form is taken only where the cross product of the frames' axes comes out nought (a sweep's
//! copies have one axis), and the radii are equal and the centres level exactly or to the
//! rounding of those numbers: otherwise the curves are not these, and the general method answers.
//!
//! # Level to rounding
//!
//! A slide square to a ring's axis is seldom so to the last bit (PF8279: the axis a revolve is
//! made about is the cross product of two directions, and nine slides in twelve stood 1e-18 off
//! level). The true curves part at a node by the root of that, or miss each other there, and the
//! general method, whose rounding there is far wider than the parting, refuses; the pair is read
//! as the level one, as `tube` reads a bend and its line (PF7390, "Numbers that are rounded"
//! there). So with radii: a sweep's filled ring has its from the section's arc, a last bit off
//! the ring's own.
//!
//! That a pair is level is asked of the stored numbers exactly (`level_as_stored`): one basis,
//! and the second centre in the plane of its `x` and `y` by an exact triple product. In the
//! coordinates of that basis, square or not, both tori have their equations of above, and the
//! curves, nodes and all, are theirs. A height along `z` that rounds to nought, or one that is
//! nought where `x` or `y` leans on `z` in its last bits, is not that.
//!
//! In every other pair the two tori as stored are the nominal ones with each point moved, by at
//! most `h` for both together: the height between the centres, the two radii's differences, what
//! the axes' own difference turns the second by, and what the frames' axes are off square and unit
//! (`SKEW`). A crossing of the two as stored is claimed only over the spans that prove one; a
//! span beside a node, where the normals' sine falls to nothing, is claimed of the surfaces alone
//! (`Walk::told`).
//!
//! *The proof on a span.* Let `p` be a point of the nominal curve and `m` a lower bound of the
//! sine between the nominal unit normals there. In the plane of the two normals through `p`, let
//! `G` be the pair of signed distances to the two tori, each read in its own stored frame:
//! `|G(p)| <= h`. The matrix `J` of the two nominal normals has least singular value
//! `sqrt(1 - |cos a|) >= m / sqrt 2`. Within `C` of either torus, `C` half the least of the tubes'
//! radii and the holes' (`R - r`) less `h`, a torus's distance is smooth and its gradient turns by
//! at most `1 / C` a unit of length, since both focal distances there are over `C`; and either
//! torus's gradient at `p` is within `2 h / C` of the nominal one's, its own frame's skew in it.
//! So over the disc of radius `d` about `p` the derivative of `G` is within `sqrt 2 (d + 2 h) / C` of `J`, and
//! `x -> x - J^-1 G(x)` contracts by `2 (d + 2 h) / (m C)`, at most a half where
//! `d + 2 h <= m C / 4`, and moves `p` by at most `sqrt 2 h / m`. It has a fixed point, a crossing
//! of the two tori as stored, within `2 sqrt 2 h / m < 3 h / m = d` (`Ring::parted`).
//!
//! *The sine.* The angle `a` between the nominal normals is given by `s = sin(a / 2)`:
//! `|t| c / rho_a` on `P`, and `|t| sqrt((R^2 - c^2) / (R^2 - r^2 t^2))` on `M`, `t = cos v`
//! (`c cos w / r` on the short slide's). Each rises with `|t|` on either side of `t = 0`, and
//! `sin a = 2 s sqrt(1 - s^2)` rises and then falls with `s`: so its least over a span is at the
//! ends of the range of `s`, which the range of `|t|` gives (`Ring::least_sine`, from these
//! expressions with their rounding taken off, not from the points).

use scx_num::budget::{Budget, Stop};
use scx_num::exact_sum::TripleProducts;
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{AXIS_TOLERANCE, Frame};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, Torus};

use super::Traced;
use super::closed_walk::{Bounds, Course, Pt, RunPt, Seg, Walk, Way, traced, wrap, zip2, zip3};
use super::net::up;
use crate::SsiError;

use core::f64::consts::{PI, TAU};

/// One torus's own axes, as its STEP angles read them.
pub(super) struct Axes<'s> {
    pub(super) torus: &'s Torus,
    pub(super) o: Point3,
    x: Vec3,
    y: Vec3,
    pub(super) z: Vec3,
}

impl<'s> Axes<'s> {
    pub(super) fn of(torus: &'s Torus) -> Self {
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
    pub(super) fn steps(&self, p: &Point3) -> [f64; 2] {
        let big = self.torus.major().mm();
        let l = *p - self.o;
        let (x, y, h) = (l.dot(self.x), l.dot(self.y), l.dot(self.z));
        let rp = fmath::hypot(x, y);
        [fmath::atan2(y, x), fmath::atan2(h, rp - big)]
    }

    /// The torus's normal at `p` (its length from the tube's centre circle, sign free).
    pub(super) fn normal(&self, p: &Point3) -> Vec3 {
        let big = self.torus.major().mm();
        let l = *p - self.o;
        let (x, y, h) = (l.dot(self.x), l.dot(self.y), l.dot(self.z));
        let rp = fmath::hypot(x, y);
        if rp == 0.0 {
            return self.z * h;
        }
        (self.x * x + self.y * y) * ((rp - big) / rp) + self.z * h
    }

    /// `p`'s distance to the torus, as computed.
    pub(super) fn distance(&self, p: &Point3) -> f64 {
        let (big, small) = (self.torus.major().mm(), self.torus.minor().mm());
        let l = *p - self.o;
        let (x, y, h) = (l.dot(self.x), l.dot(self.y), l.dot(self.z));
        (fmath::hypot(fmath::hypot(x, y) - big, h) - small).abs()
    }
}

/// How far, for each unit of a point's distance from the origin, a frame's stored axes may put it
/// from where the square unit axes about its `z` would: `x` is at most 1.5 [`AXIS_TOLERANCE`]
/// off (its lean on `z`, its length), `y = z x x` as much with its rounding, and `z` half of one.
const SKEW: f64 = 4.0 * AXIS_TOLERANCE;

/// Whether two tori of one size in the frames `a` and `b` are level exactly as they are stored:
/// both have one basis but for the axes' signs, which a torus does not tell, and `b`'s origin
/// stands in the plane through `a`'s of the stored `x` and `y`. That plane is square to the
/// stored `z` only to rounding, so the height along `z` does not say it.
fn level_as_stored(a: &Frame, b: &Frame) -> bool {
    let same = |p: Vec3, q: Vec3| p == q || p == -q;
    let ([ax, ay, az], [bx, by, bz]) = ([*a.x(), *a.y(), *a.z()], [*b.x(), *b.y(), *b.z()]);
    if !(same(ax, bx) && same(ay, by) && same(az, bz)) {
        return false;
    }
    let point = |v: Vec3| Point3::ORIGIN + v;
    let mut rise = TripleProducts::new();
    rise.add(b.origin(), point(ax), point(ay));
    rise.sub(a.origin(), point(ax), point(ay));
    rise.sign() == 0
}

/// How far apart along `z` the points `a` and `b` stand at most, of the numbers as stored: 0 only
/// where that is exactly so.
fn height(a: Point3, b: Point3, z: Vec3) -> f64 {
    let along = |x: f64, y: f64, n: f64| Expansion::difference(y, x).mul(&Expansion::of(n));
    let sum = along(a.x, b.x, z.x)
        .add(&along(a.y, b.y, z.y))
        .add(&along(a.z, b.z, z.z));
    if sum.sign() == 0 {
        return 0.0;
    }
    let far = sum.enclosure();
    // the axis is a unit vector to its rounding
    up(far.lo.abs().max(far.hi.abs()) * (1.0 + 8.0 * f64::EPSILON))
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
    /// Whether `c < r`: family `M` is walked by its ellipse's angle (module docs).
    short: bool,
    /// How far the second torus may stand from the form's: 0 where the centres are level and the
    /// radii equal exactly (module docs, "Level to rounding").
    level: f64,
    /// How far from either torus its distance is smooth and bends by at most one over this: half
    /// the least of both tubes' radii and both holes' (module docs, "Level to rounding").
    clearance: f64,
    /// The rounding of `c`, and of `k`.
    e_c: f64,
    e_k: f64,
    /// The bounds of `|S_uu|`, `|S_uv|`, `|S_vv|` of each torus's uv.
    d2: [[f64; 3]; 2],
    bar: f64,
    nodes: Vec<Pt>,
}

impl<'s> Ring<'s> {
    /// The pair of `a` and `b`, whose numbers are rounded by `stored` ([`super::tube::stored`]),
    /// where it is this module's; its branches are held to `bar`.
    fn of(a: &'s Surface, b: &'s Surface, stored: f64, bar: f64) -> Option<Self> {
        let (Surface::Torus(ta), Surface::Torus(tb)) = (a, b) else {
            return None;
        };
        let (big, small) = (ta.major().mm(), ta.minor().mm());
        // A place or a radius worked out from the ring's section is rounded at the ring's own size,
        // however short the slide.
        let eps = f64::EPSILON;
        let (wide, thick) = (
            (tb.major().mm() - big).abs(),
            (tb.minor().mm() - small).abs(),
        );
        let way = (tb.frame().origin() - ta.frame().origin()).length();
        let near = stored + 8.0 * eps * (big + small + way);
        // One size: other radii make other curves.
        if wide > near || thick > near {
            return None;
        }
        let (aa, ab) = (Axes::of(ta), Axes::of(tb));
        let za = *ta.frame().z();
        let zb = *tb.frame().z();
        let o = ab.o - aa.o;
        // Parallel axes exactly, and level centres.
        let rise = o.dot(za);
        if za.cross(zb).length() != 0.0 || rise.abs() > near {
            return None;
        }
        // Level exactly, or by how much the two tori as stored may stand off the nominal pair
        // (module docs, "Level to rounding").
        let level = if wide + thick == 0.0 && level_as_stored(ta.frame(), tb.frame()) {
            0.0
        } else {
            let rise_most = height(ta.frame().origin(), tb.frame().origin(), za);
            // Axes stored apart, though their cross product rounds to nought, turn the second
            // torus about its centre by at most twice their difference.
            let apart = (za - zb).length().min((za + zb).length());
            let reach = big.max(tb.major().mm()) + small.max(tb.minor().mm());
            let tilt = 2.0 * apart * reach;
            let skew = 2.0 * SKEW * reach;
            [rise_most, wide, thick, tilt, skew]
                .into_iter()
                .fold(0.0, |sum, part| up(sum + part))
        };
        let o = o - za * rise;
        let d = o.length();
        let c = 0.5 * d;
        // `c < R - r`, with room for `c`'s rounding: family `P`'s factors stay positive, and so
        // do `M`'s past `r` (module docs). Under it, `M`'s two loops, nearest where `Z` is least,
        // and the two tori themselves stand apart by more than the branches' bounds: nearer, the
        // loops are one node, or the tori one surface, at the bar.
        let e_c = up(8.0 * eps * (o.x.abs() + o.y.abs() + o.z.abs()) + 2.0 * eps * c);
        let short = c < small;
        let clear = if short {
            let least = (small - c - e_c).max(0.0) * (small + c);
            least.sqrt() > 2.0 * bar && c - e_c > 2.0 * bar
        } else {
            c - e_c > small
        };
        if !(clear && c + e_c < big - small) {
            return None;
        }
        let ex = o.normalized()?.as_vec();
        let inner = small
            .min(tb.minor().mm())
            .min(big - small)
            .min(tb.major().mm() - tb.minor().mm())
            * (1.0 - 4.0 * eps);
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
            short,
            level,
            clearance: 0.5 * (inner - level).max(0.0),
            e_c,
            e_k,
            d2: [ta.second_partials_most(), tb.second_partials_most()],
            bar,
            nodes: Vec::new(),
        })
    }

    /// Family `way.s`'s `k`: `M` for `s < 0`, else `P` (a node's `s = 0` is on both, at
    /// `X = 0`).
    fn k_of(&self, way: Way) -> f64 {
        if way.s < 0.0 { self.k } else { 0.0 }
    }

    /// Whether `way` is the short slide's family `M`, walked by its ellipse's angle.
    fn on_ellipse(&self, way: Way) -> bool {
        self.short && way.s < 0.0
    }

    /// A lower bound of the sine between the nominal pair's unit normals along the curve `way`
    /// from its angle `t0` to `t1`, 0 where the span may reach a node (module docs, "Level to
    /// rounding").
    fn least_sine(&self, way: Way, t0: f64, t1: f64) -> f64 {
        let (big, small, c) = (self.big, self.small, self.c);
        let slack = 32.0 * f64::EPSILON;
        // `t = cos v` over the span, which passes no quarter turn unless it reaches a node.
        let scale = if self.on_ellipse(way) { c / small } else { 1.0 };
        let (a, b) = (fmath::cos(t0) * scale, fmath::cos(t1) * scale);
        if a * b <= 0.0 || (t1 - t0).abs() >= PI {
            return 0.0;
        }
        let (lo, hi) = (t0.min(t1), t0.max(t1));
        let least = a.abs().min(b.abs());
        let most = if (lo / PI - slack).ceil() * PI <= hi + slack * PI {
            scale
        } else {
            a.abs().max(b.abs())
        };
        // `sin(a / 2)` rises with `|t|`.
        let half = |t: f64| {
            if way.s < 0.0 {
                let (f, g) = (small * t / big, c / big);
                t * (((1.0 - g) * (1.0 + g)) / ((1.0 - f) * (1.0 + f))).sqrt()
            } else {
                t * c / (big + small * a.signum() * t)
            }
        };
        // `c`'s rounding, and that of a few operations on factors no nearer nought than these.
        let near = (1.0 - c / big).min(1.0 - small / big);
        let off = (self.e_c / c + self.e_c / big + slack) / near + slack;
        let low = half((least - slack).max(0.0)) * (1.0 - off) - off * slack;
        let high = half((most + slack).min(1.0)) * (1.0 + off);
        if low <= 0.0 || high >= 1.0 || off >= 0.5 {
            return 0.0;
        }
        // `sin a = 2 s sqrt(1 - s^2)` rises and falls once: least at an end.
        let sine = |s: f64| 2.0 * s * ((1.0 - s) * (1.0 + s) - slack).max(0.0).sqrt();
        sine(low).min(sine(high)) * (1.0 - slack)
    }

    /// How far a crossing of the two tori as stored may stand from a point of the nominal curve
    /// where the nominal normals' sine is at least `sine`; infinite where none is proved (module
    /// docs, "Level to rounding").
    fn parted(&self, sine: f64) -> f64 {
        if sine <= 0.0 {
            return f64::INFINITY;
        }
        let rho = up(3.0 * self.level / sine);
        let turned = up(rho + 2.0 * self.level);
        if turned <= 0.25 * sine * self.clearance && turned <= self.clearance {
            rho
        } else {
            f64::INFINITY
        }
    }

    /// A bound on `|p''(w)|` along the short slide's `M` over the span of `w` from `w0` to `w1`
    /// (module docs, "Bounds"), from the most of `|cos w|` there.
    fn ellipse_curvature(&self, w0: f64, w1: f64) -> f64 {
        let eps = f64::EPSILON;
        let (r, c) = (self.small, self.c);
        let (lo, hi) = (w0.min(w1), w0.max(w1));
        let most = if (lo / PI).ceil() * PI <= hi {
            1.0
        } else {
            (fmath::cos(lo).abs().max(fmath::cos(hi).abs()) + 4.0 * eps).min(1.0)
        };
        let side = c * most;
        let g = (r - side) * (r + side) * (1.0 - 8.0 * eps) - up(2.0 * (r + c) * self.e_c);
        if g <= 0.0 {
            return f64::INFINITY;
        }
        let root = g.sqrt() * (1.0 - 2.0 * eps);
        let c2 = up(c * c + 2.0 * c * self.e_c);
        up(self.big + c2 / root + c2 * c2 / (4.0 * g * root))
    }

    /// A bound on `|p''(v)|` along family `way.s` over the span of `v` from `v0` to `v1`
    /// (module docs, "Bounds"), from the ranges of `cos v` and `|sin v|` there; infinite
    /// where `F` may reach zero.
    fn curvature(&self, way: Way, v0: f64, v1: f64) -> f64 {
        if self.on_ellipse(way) {
            return self.ellipse_curvature(v0, v1);
        }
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
    /// the sign of `Y`, `way.s` the family (module docs); on the short slide's `M`, at `w = v`,
    /// `way.sigma` the sign of `Z`.
    fn point(&self, v: f64, way: Way) -> Pt {
        if self.on_ellipse(way) {
            return self.ellipse_point(v, way);
        }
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
        // The forward error of `Y`: each factor to `c`'s and `k`'s rounding and its own few
        // units, `F` to their cross terms and its rounding, the root to `dF / |Y|` or
        // `sqrt(dF)`; `X` to `k`'s.
        let e_f = up(self.e_c + e_k + 4.0 * eps * (big + c + small + k));
        let df = up(f1.abs() * e_f + f2.abs() * e_f + e_f * e_f + 2.0 * eps * ff.abs());
        let root = if y == 0.0 {
            df.sqrt()
        } else {
            df.sqrt().min(df / y.abs())
        };
        let off = up(root * (1.0 + 4.0 * eps) + e_k);
        self.placed(v, way, [x, y, z], off)
    }

    /// The short slide's `M` at its ellipse's angle `w` (module docs).
    fn ellipse_point(&self, w: f64, way: Way) -> Pt {
        let eps = f64::EPSILON;
        let (big, small, c) = (self.big, self.small, self.c);
        let (sw, cw) = fmath::sin_cos(w);
        let flat = ((big - c) * (big + c)).sqrt();
        let g = (small - c * cw) * (small + c * cw);
        let up_to = g.max(0.0).sqrt();
        // The forward error: `Y` to `c`'s rounding over the root, `Z` to its square's over the
        // root, each with its own few units.
        let e_y = c * self.e_c / flat + 4.0 * eps * big;
        let dg = 2.0 * small * (self.e_c + 4.0 * eps * small);
        let e_z = dg.sqrt().min(dg / up_to);
        let at = [big * cw, flat * sw, way.sigma * up_to];
        self.placed(w, way, at, up(e_y + e_z + 4.0 * eps * big))
    }

    /// The point `at` of the pair's axes as a walk's, on `way` at its angle `t`, `off` from the
    /// exact curve before it is placed.
    fn placed(&self, t: f64, way: Way, [x, y, z]: [f64; 3], off: f64) -> Pt {
        let eps = f64::EPSILON;
        let (big, small, c) = (self.big, self.small, self.c);
        let p = self.m + self.ex * x + self.ey * y + self.ez * z;
        // The placement adds its own rounding.
        let reach = [p.x, p.y, p.z, self.m.x, self.m.y, self.m.z, big + small + c]
            .iter()
            .fold(1.0_f64, |m, q| m.max(q.abs()));
        let fe = up(off + 16.0 * eps * reach);
        let res = up(self.a.distance(&p).max(self.b.distance(&p)) + 64.0 * eps * reach);
        Pt {
            t,
            way,
            w: y,
            p,
            st: self.a.steps(&p),
            sk: self.b.steps(&p),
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

    // A node's own angle is the tube's, `+- pi / 2`; on the short slide's `M` it stands at
    // `w = +- pi / 2`, by its side.
    fn place(&self, a: &Pt, b: &Pt) -> f64 {
        if a.way.s == 0.0 && self.on_ellipse(b.way) {
            (0.5 * PI).copysign(a.w)
        } else {
            a.t
        }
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
        let from = self.place(a, b);
        let dv = wrap(self.place(b, a) - from, TAU);
        let curv = self.curvature(self.way(a, b), from, from + dv);
        if curv.is_finite() {
            to = to.min(up(near + 0.125 * curv * dv * dv + a.fe.max(b.fe)));
        }
        // Of a pair level to rounding alone, a crossing of the two stands off the form's curve
        // (module docs, "Level to rounding"); a node's own span proves none.
        let cross = if self.level == 0.0 {
            to
        } else if a.way.s == 0.0 || b.way.s == 0.0 {
            f64::INFINITY
        } else {
            up(to + self.parted(self.least_sine(self.way(a, b), from, from + dv)))
        };
        Bounds { on, to, cross }
    }

    // By the curve's own second derivative (module docs, "Bounds"), whichever family it is on.
    fn course(&self, a: &Pt, b: &Pt, _: bool) -> Course {
        let from = self.place(a, b);
        let dv = wrap(self.place(b, a) - from, TAU);
        let curv = self.curvature(self.way(a, b), from, from + dv);
        Course {
            off: up(0.125 * curv * dv * dv + a.fe.max(b.fe)),
            long: f64::INFINITY,
            still: [[false; 2]; 2],
            steady: [[false; 2]; 2],
            ends: f64::INFINITY,
        }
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
        [self.a.normal(&p.p), self.b.normal(&p.p)]
    }

    fn told(&self) -> bool {
        self.level == 0.0
    }

    fn read_across(&self) -> f64 {
        self.level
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
/// level and `c < R - r` apart, `c` clear of `r` at the bar (module docs). Decided from the
/// surfaces alone.
pub(super) fn tangent(a: &Surface, b: &Surface, stored: f64, bar: f64) -> bool {
    Ring::of(a, b, stored, bar).is_some()
}

/// Where two ring tori of one size on parallel axes meet within the extents (module docs);
/// `None` for any other pair, or where a span cannot meet `bar` (the general method answers
/// then).
pub(super) fn closed(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    stored: f64,
    bar: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    let Some(mut ring) = Ring::of(a, b, stored, bar) else {
        return Ok(None);
    };
    let half = 0.5 * PI;
    // the nodes: `(sigma, top)` at `v = pi / 2`, `(sigma, bottom)` at `-pi / 2`
    let mut nodes = Vec::new();
    let mut cuts = Vec::new();
    for sigma in [1.0, -1.0] {
        let top = nodes.len();
        nodes.push(ring.point(half, Way { sigma, s: 0.0 }));
        nodes.push(ring.point(-half, Way { sigma, s: 0.0 }));
        let families: &[f64] = if ring.short { &[1.0] } else { &[1.0, -1.0] };
        for &s in families {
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
    if ring.short {
        // `M` over the top circles, then under the bottom ones, each cut at its two nodes
        for (sigma, level) in [(1.0, 0), (-1.0, 1)] {
            let way = Way { sigma, s: -1.0 };
            for (d0, ends) in [(-half, [2 + level, level]), (half, [level, 2 + level])] {
                let seg = Seg {
                    side: 1.0,
                    way,
                    d0,
                    d1: d0 + PI,
                };
                cuts.push((vec![seg], Some(ends)));
            }
        }
    }
    ring.nodes.clone_from(&nodes);
    traced(&ring, cuts, &nodes, &[], [ae, be], [a, b], budget, stop)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_num::frame::Sense;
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

    /// Only one size, parallel axes, level centres and `c < R - r`, clear of `r` and of nought at
    /// the bar, are the form's.
    #[test]
    fn the_form_is_taken_exactly() {
        let a = ring([0.0; 3], [0.0, 0.0, 1.0], 10.0, 2.0);
        let of = |o: [f64; 3], z: [f64; 3], big: f64, small: f64| {
            Ring::of(&a, &ring(o, z, big, small), 0.0, 1e-5).is_some()
        };
        assert!(of([5.0, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 2.0));
        assert!(of([0.0, -15.0, 0.0], [0.0, 0.0, -1.0], 10.0, 2.0));
        // another size
        assert!(!of([5.0, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 2.5));
        assert!(!of([5.0, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0 + 1e-9, 2.0));
        // radii worked out from their arcs, a last bit off
        assert!(of(
            [5.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            10.0_f64.next_down(),
            2.0_f64.next_up()
        ));
        // raised by more than rounding, or tilted
        assert!(of([5.0, 0.0, 1e-15], [0.0, 0.0, 1.0], 10.0, 2.0));
        assert!(!of([5.0, 0.0, 1e-9], [0.0, 0.0, 1.0], 10.0, 2.0));
        assert!(!of([5.0, 0.0, 0.0], [1e-9, 0.0, 1.0], 10.0, 2.0));
        // under `r`, down to a slide the bar still tells from none
        assert!(of([3.9, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 2.0));
        assert!(of([0.0, 1e-3, 0.0], [0.0, 0.0, 1.0], 10.0, 2.0));
        assert!(!of([0.0, 3e-5, 0.0], [0.0, 0.0, 1.0], 10.0, 2.0));
        // `c = r`, or within the bar of it (family `M`'s loops touch), or `c >= R - r` (`P`'s)
        assert!(!of([4.0, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 2.0));
        assert!(!of([4.0 - 1e-10, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 2.0));
        assert!(!of([16.0, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 2.0));
        // the same torus
        assert!(!of([0.0; 3], [0.0, 0.0, 1.0], 10.0, 2.0));
    }

    /// The span curvature bound holds against `p''` by second differences over each family.
    #[test]
    fn curvature_bounds_the_curves() {
        let a = ring([0.0; 3], [0.0, 0.0, 1.0], 10.0, 2.0);
        for (h, s) in [5.0, 3.96, 2.0, 0.02]
            .into_iter()
            .flat_map(|h| [(h, 1.0), (h, -1.0)])
        {
            let b = ring([h, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 2.0);
            let r = Ring::of(&a, &b, 0.0, 1e-5).unwrap();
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

    /// The nominal sine's lower bound over a span is under the sine at each of its points, and
    /// not far under the least of them; none is given over a node.
    #[test]
    fn least_sine_is_under_every_sine() {
        let a = ring([0.0; 3], [0.0, 0.0, 1.0], 10.0, 2.0);
        for (h, s) in [15.0, 5.0, 3.96, 2.0, 0.02]
            .into_iter()
            .flat_map(|h| [(h, 1.0), (h, -1.0)])
        {
            let b = ring([h, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 2.0);
            let r = Ring::of(&a, &b, 0.0, 1e-5).unwrap();
            let way = Way { sigma: 1.0, s };
            for i in 0..48 {
                let t0 = -0.5 * PI + 0.01 + TAU * f64::from(i) / 48.0;
                let t1 = t0 + TAU / 48.0;
                let bound = r.least_sine(way, t0, t1);
                assert_eq!(bound, r.least_sine(way, t1, t0));
                if fmath::cos(t0) * fmath::cos(t1) <= 0.0 {
                    assert_eq!(bound, 0.0, "{h} {s} {t0}");
                    continue;
                }
                let mut least = f64::INFINITY;
                for j in 0..=16 {
                    let t = t0 + (t1 - t0) * f64::from(j) / 16.0;
                    let [na, nb] = r.normals(&r.point(t, way));
                    least = least.min(na.cross(nb).length() / (na.length() * nb.length()));
                }
                assert!(
                    bound <= least * (1.0 + 1e-12),
                    "{h} {s} {t0}: {bound} {least}"
                );
                assert!(bound >= 0.95 * least, "{h} {s} {t0}: {bound} {least}");
            }
        }
    }

    /// The height is nought only where the stored numbers' is (review 1267B's control).
    #[test]
    fn a_rise_that_rounds_to_nought_is_seen() {
        let s = 1.0 / 3.0_f64.sqrt();
        let z = Vec3::new(s, s, s);
        let to = Point3::new(256.0, fmath::exp2(-46.0), -256.0);
        assert_eq!((to - Point3::ORIGIN).dot(z), 0.0);
        let h = height(Point3::ORIGIN, to, z);
        assert!((8.2e-15..8.21e-15).contains(&h), "{h}");
        let level = height(Point3::ORIGIN, Point3::new(256.0, 0.0, -256.0), z);
        assert_eq!(level, 0.0);
        // and what the subtraction of the two places rounds away
        let low = Point3::new(1.0, 0.0, 0.0);
        let high = Point3::new(fmath::exp2(-60.0), 0.0, 1.0);
        let slant = Vec3::new(1.0, 0.0, 1.0);
        assert_eq!((high - low).dot(slant), 0.0);
        assert!(height(low, high, slant) >= fmath::exp2(-60.0));
    }

    /// Level is asked in the stored basis (review 1268R's control): with `x` leaning on `z` by
    /// four epsilons, a centre moved along the world's x leaves the plane of `x` and `y`, though
    /// it has no height along `z`, and one moved along that `x` does not.
    #[test]
    fn level_is_asked_in_the_stored_basis() {
        let lean = Vec3::new(1.0, 0.0, fmath::exp2(-50.0));
        let at = |o: [f64; 3], x: Vec3, z: Vec3| {
            Frame::from_axes(Point3::new(o[0], o[1], o[2]), x, z).unwrap()
        };
        let a = at([0.0; 3], lean, Vec3::Z);
        assert!(!level_as_stored(&a, &at([256.0, 0.0, 0.0], lean, Vec3::Z)));
        let along = [256.0, 0.0, 256.0 * lean.z];
        assert!(level_as_stored(&a, &at(along, lean, Vec3::Z)));
        assert!(level_as_stored(&a, &at(along, -lean, -Vec3::Z)));
        // another basis, square or not, is not told
        assert!(!level_as_stored(&a, &at(along, Vec3::X, Vec3::Z)));
        assert!(!level_as_stored(&a, &at([0.0; 3], Vec3::Y, Vec3::Z)));
        let square = at([0.0; 3], Vec3::X, Vec3::Z);
        assert!(level_as_stored(
            &square,
            &at([256.0, 3.0, 0.0], Vec3::X, Vec3::Z)
        ));
    }
}
