// Written for solidcorex. Apache-2.0.
//! A plane cutting a screw-swept wall of a line, in closed form on the wall's net (row
//! PF1572, the plane part; PF1577: the bar end plane of a screwed polygon body), and a plane
//! through the axis cutting a meridian wall along its section. Beyond the pin, whose SMLib
//! general intersector reads the pair on the net.
//!
//! The wall's net turns every profile point on an exact rational quadratic arc about the axis
//! and lifts it by a rational quadratic, the same map for every point at one net parameter
//! `t` (the screw at a fixed angle is affine in the point). For a line profile
//! `P(v) = o + v d` over the range `[a, b]` the net is therefore affine in `v`: with the rows
//! `O(t)` of `P(a)` and `D(t)` of `P(b)` ([`Screw::path`], homogeneous `O_h / w`, `D_h / w`, one
//! weight `w`), `B(s, t) = O(t) + s (D(t) - O(t))` at the place `s = (v - a) / (b - a)` between
//! them ([`Ruled`]). Both are the net's own edges, so the wall is read between them only. Read
//! from the rows of `o` and `o + d`, it would stand off by `v` times their rounding: more than
//! the tolerance for a direction of almost no length, or an origin far down the line.
//!
//! A plane `n . x = c` (unit `n`) meets it where `f = n . B - c = 0`, and `w f` is affine in
//! `s` with quadratic coefficients: `w f = g_o + s (g_d - g_o)`, `g_o = n . O_h - c w`,
//! `g_d = n . D_h - c w`, scalar quadratics in each span's Bernstein form. So
//!
//! - on a boundary row `s = s_k`, `q_k = g_o + s_k (g_d - g_o)` is `w` times the row's signed
//!   distance from the plane; the section lies inside `[s_0, s_1]` exactly where `q_0` and
//!   `q_1` have opposite signs, and its ends on the rows are their roots ([`bernstein_roots`]);
//! - there `s(t) = -g_o / (g_d - g_o)`, and the section's point is the rational quartic
//!   `(g_d O_h - g_o D_h) / (w (g_d - g_o))`, built per span by the Bernstein product, exact on
//!   the net to rounding (and within the net's bound of the definition);
//! - where `q_0` and `q_1` vanish together the whole ruling at that `t` lies in the plane: a
//!   line, cut where the wall's normal is the plane's (`(N x n) . d` changes sign, affine in
//!   `s`), the only places the section branches; the quartics ending there share the factor
//!   `t - t*`, divided out of both.
//!
//! Every value tested is a sign of an exact polynomial of the net's control data; nothing is
//! sampled. Curves are clipped to the plane's extent by the roots of its sides along them.
//! `Empty` only where `|q_k| > (tol + bound) w` on both rows by the Bernstein coefficients
//! (with `f` affine in `s`, every point of the patch is then that far from the plane).
//! `None` (the general way) for a law, another generator or motion, a near ruling (both rows
//! within the tolerance but not the rounding of the plane), a weight that does not keep one
//! sign, or a net bound over the tolerance.
//!
//! **How far off the true section** ([`IntersectionCurve::to_branch`], #4735). At the net's `t` the
//! definition turns a point by the same angle `theta(t)` and lifts it otherwise, by `e` along the
//! axis `k`, `|e|` at most [`Screw::approx`]. So the net's ruling at `t` is the true one moved by
//! `e k`, and a plane `n` meets both, the true one at a point `v'`. With `d` the ruling's unit
//! direction the two points are apart by `e (d (n . k) / (n . d) - k)`, of the size
//! `|e| sqrt((n . k / n . d - d . k)^2 + 1 - (d . k)^2)`: `d . k` is one number for the whole wall,
//! and the square is convex in `1 / (n . d)`, so it is largest at an end of the range `n . d` takes,
//! which the spans' coefficients over their weights enclose. What else the curve is off (`r` from
//! the net, `g` from the plane) adds at most `(r + g) / |n . d| + r`. This is no distance from the
//! surfaces: at a small angle it is many times that. Each ruling between the curve's ends meets the
//! plane once, so every true common point there is that near the curve's point on its ruling.
//! A point of the true section over a turn the curve doesn't reach lies as near the wall's own row.
//! For a cone it isn't worked out: nothing asks.
//!
//! **A cone on the screw's axis** (row PF2616: a thread's flank against the chamfer cut
//! across its rim). The net turns each row about the screw's axis on exact arcs, so its point
//! at `(t, v)` stands as far from the axis as the profile's point `P(v)` does; for a profile
//! line in a half plane through the axis that distance is affine in `s`,
//! `rho(s) = rho_m + (s - s_m) beta`, measured at the middle `s_m` of the window asked for, which
//! is off the axis where the rows or the line's origin may not be. A cone on the same axis, radius `r + k h` at the
//! height `h` along its axis, is the line `rho = r + k h` in that half plane, and
//! `f = (rho - r - k h) / sqrt(1 + k^2)` is the signed distance from it there. The height is
//! `w h = z . X_h - w (z . o)` on the net, so `w f` is affine in `s` with quadratic
//! coefficients, as the plane's: `g = n . X_h + c_row w` with `n = -k z / sqrt(1 + k^2)` and
//! a constant `c_row` per row (the plane's `n` and `-c`). Every step above is the same with
//! these scalars. Projecting onto the half plane `(rho, h)` moves no two points apart, and the
//! cone face (one nappe, its radius above nought over its heights) projects onto the line, so
//! `|f|` is no more than a wall point's distance from the face: the `Empty` test holds as the
//! plane's. Taken where the cone's axis is the screw's within a thousandth of the tolerance
//! over the reach, the face holds a whole turn or a wedge (its heights clip, sides square
//! to the axis, and a wedge's two half planes through the axis, each linear in the point as
//! the plane's sides are: both for a wedge of less than half a turn, either for a wider one), and the profile's distance from the
//! axis stays above nought; a profile line off the half plane adds its bound on the bend of
//! `rho` (`(s - s_m)^2 |b_perp|^2 / 2 rho`) to each curve's deviation, and the axes' miss twice. A
//! whole ruling on the cone (a flank of the cone's own slope) goes the general way. The cone's
//! pcurve is not given (its `u` is no rational function of the point): the curve only, as the
//! cylinder's helices (`screw.rs`).
//!
//! **Meridian walls.** A wall whose generator is a meridian section `M` (the screw of `M` over
//! the turn `theta`, `M` in the half-plane along its radial `e`) lies at the turn `theta` in
//! the half-plane at `e` turned by `theta`. A plane through the axis is two such half-planes,
//! so it meets the wall exactly along `M` placed at each turn taking `e` onto one of them: the
//! net's isoline at `u = param_at(theta)`, a straight line in the wall's uv, on the definition
//! itself. The curve is `M`'s fit placed (turned and lifted, its control points enclosed over
//! the turn's interval), within the fit's certified bound and the placement's width of the
//! true section, plus how far the plane may stand from one through the axis over the angle
//! it makes with the wall (`|n . N| <= |lambda| / r`: `N` is square to `S_theta = r t +
//! lambda k`). Along it `(N x n) . C' = |C'|^2 (S_theta . n) = +-r |C'|^2`: one sense.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_algo::bernstein::{RootLimits, bernstein_roots};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::trig::Trig;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::bezier::{self, elevate, product_matrix};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{
    Cone, Cylinder, Definition, Generator, Motion, Plane, Procedural, Screw, Surface,
};

use super::coaxial::{Form, Revolution};
use super::screw::MAX_TURNS;
use super::screw_gap::{self, Under};
use super::section::Order;
use super::{Contact, GivenPcurve, Intersection, IntersectionCurve, IntersectionPoint};

/// The line a screw wall is swept from over its range, as its two rows are made and read: one
/// way for every section on the wall's net (a plane's, a cone's, and a cylinder's off the axis,
/// `screw_cross`).
///
/// The rows are those of the line's points at the range's own ends, and a `v` of the wall is
/// read at its place between them, from 0 to 1. They are the net's first and last columns, to
/// the bit, and what they are rounded by is in the wall's own bound. A range of `[0, 1]` has
/// each `v` as its place.
#[derive(Clone, Copy)]
pub(super) struct Ruled {
    /// The line's points at the range's ends.
    ends: [Point3; 2],
    /// The line's velocity in the wall's `v`.
    direction: Vec3,
    range: Extent1d,
}

impl Ruled {
    /// The line `origin + v direction` over `range`, which has a length.
    pub(super) fn new(origin: Point3, direction: Vec3, range: Extent1d) -> Self {
        Self {
            ends: [range.min(), range.max()].map(|v| origin + direction * v),
            direction,
            range,
        }
    }

    /// The rows of both ends under `m`.
    pub(super) fn rows(&self, m: &Screw) -> Option<[NurbsCurve<3>; 2]> {
        let [a, b] = self.ends;
        Some([m.path(a).ok()?, m.path(b).ok()?])
    }

    /// The place between the rows of the wall's parameter `v`.
    pub(super) fn place(&self, v: f64) -> f64 {
        (v - self.range.min()) / self.range.length()
    }

    /// The wall's parameter at the place `s`.
    fn at(&self, s: f64) -> f64 {
        self.range.min() + s * self.range.length()
    }

    /// The line from the first row to the second, over places.
    fn across(&self) -> (Point3, Vec3) {
        (self.ends[0], self.direction * self.range.length())
    }

    /// The farthest from the origin that lies what the rows' points are worked out from, over
    /// the wall's parameters `v`, or `cutter` if that is farther. The line's own origin is no
    /// farther: it lies within `|v| |direction|` of its point at `v`, between the ends.
    pub(super) fn reach(&self, v: [f64; 2], cutter: f64) -> f64 {
        self.farthest(cutter) + (v[0].abs().max(v[1].abs()) * self.direction.length())
    }

    /// The farthest from the origin that lies what is worked out from the rows' points
    /// themselves, over the places `s` between them, or `cutter` if that is farther: as large
    /// as the wall, wherever its line starts.
    pub(super) fn reach_between(&self, s: [f64; 2], cutter: f64) -> f64 {
        let (_, along) = self.across();
        self.farthest(cutter) + (s[0].abs().max(s[1].abs()) * along.length())
    }

    /// The farther end's distance from the origin, or `cutter` if that is more.
    fn farthest(&self, cutter: f64) -> f64 {
        self.ends
            .iter()
            .map(|p| p.to_vec().length())
            .fold(cutter, f64::max)
    }
}

/// One span of the rows: its parameters and, per control point, `(g_o, g_d, O_h, D_h, w)`.
struct Span {
    t: [f64; 2],
    go: [f64; 3],
    gd: [f64; 3],
    oh: [[f64; 3]; 3],
    dh: [[f64; 3]; 3],
    w: [f64; 3],
}

impl Span {
    /// `q_k` at the boundary row at the place `s`, in Bernstein form.
    fn q(&self, s: f64) -> [f64; 3] {
        let mut out = [0.0; 3];
        for ((x, &o), &d) in out.iter_mut().zip(&self.go).zip(&self.gd) {
            *x = o + s * (d - o);
        }
        out
    }

    /// The section's homogeneous quartic `(g_d O_h - g_o D_h, w (g_d - g_o))` over the span.
    fn quartic(&self) -> [[f64; 4]; 5] {
        // C(2, i) C(2, j) / C(4, i + j)
        const C: [[f64; 3]; 3] = [
            [1.0, 0.5, 1.0 / 6.0],
            [0.5, 2.0 / 3.0, 0.5],
            [1.0 / 6.0, 0.5, 1.0],
        ];
        let mut out = [[0.0; 4]; 5];
        for (i, ((&gd, &go), row)) in self.gd.iter().zip(&self.go).zip(&C).enumerate() {
            for (j, (((oh, dh), &w), &c)) in self
                .oh
                .iter()
                .zip(&self.dh)
                .zip(&self.w)
                .zip(row)
                .enumerate()
            {
                let Some(k) = out.get_mut(i + j) else {
                    continue;
                };
                for ((x, &o), &d) in k.iter_mut().zip(oh).zip(dh) {
                    *x += c * (gd * o - go * d);
                }
                if let Some(x) = k.get_mut(3) {
                    *x += c * (gd - go) * w;
                }
            }
        }
        out
    }
}

impl Span {
    /// The section's homogeneous pcurve on the wall's uv over the span, `(t W, v W, W)` with
    /// `W = g_d - g_o` and `v W = a W - (b - a) g_o` for the wall's `range` `[a, b]` (the
    /// place `s(t) = -g_o / (g_d - g_o)`), a cubic padded to the quartic's four coordinates
    /// (the third zero) so it splits and divides alike.
    fn pcurve(&self, range: Extent1d) -> [[f64; 4]; 4] {
        let [t0, t1] = self.t;
        let [d0, d1, d2] = self.gd;
        let [o0, o1, o2] = self.go;
        let w = [d0 - o0, d1 - o1, d2 - o2];
        let raise = |a: [f64; 3]| {
            [
                a[0],
                (a[0] + 2.0 * a[1]) / 3.0,
                (2.0 * a[1] + a[2]) / 3.0,
                a[2],
            ]
        };
        // The linear `t` times the quadratic `W`, in cubic Bernstein form.
        let tw = [
            t0 * w[0],
            (2.0 * t0 * w[1] + t1 * w[0]) / 3.0,
            (t0 * w[2] + 2.0 * t1 * w[1]) / 3.0,
            t1 * w[2],
        ];
        let (a, length) = (range.min(), range.length());
        let vw = [(w[0], o0), (w[1], o1), (w[2], o2)].map(|(w, g)| a * w - length * g);
        let (vw, ww) = (raise(vw), raise(w));
        let mut out = [[0.0; 4]; 4];
        for (((o, &t), &v), &w) in out.iter_mut().zip(&tw).zip(&vw).zip(&ww) {
            *o = [t, v, 0.0, w];
        }
        out
    }
}

/// The part `x` of `[0, 1]` of a Bezier polynomial ([`bezier::part`]), divided by `s` where
/// `left` and by `1 - s` where `right` (a ruling's end, where every coordinate vanishes) and
/// raised back to its degree.
fn part_of(c: &[[f64; 4]], x: [f64; 2], [left, right]: [bool; 2]) -> Option<Vec<[f64; 4]>> {
    let mut part = bezier::part(c, x).ok()?;
    let mut dropped = 0;
    if left {
        part = divide_left(&part);
        dropped += 1;
    }
    if right {
        part = divide_right(&part);
        dropped += 1;
    }
    if dropped > 0 {
        part = elevate(&part, dropped).ok()?;
    }
    Some(part)
}

/// The value at `s` in `[0, 1]` of a quadratic in Bernstein form.
fn at2(c: [f64; 3], s: f64) -> f64 {
    let r = 1.0 - s;
    c[0] * r * r + 2.0 * c[1] * r * s + c[2] * s * s
}

/// The wall `wall` over `we` cut by `plane` over `pe`, within `tol` mm (module docs). The
/// curves run along `n_wall x n_plane` for [`Order::PlaneSecond`], the other way for
/// [`Order::PlaneFirst`].
pub(super) fn section(
    wall: &Procedural,
    we: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    cut(wall, we, Cutter::Plane { plane, pe }, tol, order)
}

/// The wall `wall` over `we` cut by the cone `cone` (the surface `c`) over `ce` on the
/// screw's axis, within `tol` mm (module docs, "A cone on the screw's axis"; row PF2616).
/// The curves run along `n_wall x n_cone` for [`Order::PlaneSecond`] (the cone second), the
/// other way for [`Order::PlaneFirst`]. `None` outside the cases taken: the general way.
pub(super) fn cone_section(
    wall: &Procedural,
    we: &Extent2d,
    (c, cone): (&Surface, &Cone),
    ce: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    let rev = Revolution::of(c, ce)?;
    let Form::Cone { r, k } = rev.form else {
        return None;
    };
    cut(wall, we, Cutter::Cone { cone, rev, r, k }, tol, order)
}

/// What cuts the wall: a plane over its extent, or a cone on the screw's axis (module docs);
/// or a cylinder off the screw's axis, whose section `screw_cross` builds and which only clips
/// and orients its curves here.
#[derive(Clone, Copy)]
pub(super) enum Cutter<'a> {
    Plane {
        plane: &'a Plane,
        pe: &'a Extent2d,
    },
    /// The cone over its extent ([`Revolution`]), its radius `r + k h` at the height `h`.
    Cone {
        cone: &'a Cone,
        rev: Revolution,
        r: f64,
        k: f64,
    },
    /// A cylinder over its extent ([`Revolution`]): its heights and angles clip as a cone's.
    Cylinder {
        cylinder: &'a Cylinder,
        rev: Revolution,
    },
}

/// The cutter's level function on the wall's rows (module docs): `g = n . X_h + c_row w` on a
/// row's homogeneous point, its signed distance times `w`; with the farthest the cutter's
/// data reaches from the origin, and the deviation the function carries past the rounding (a
/// cone's: the profile's bend off the half plane and the axes' miss).
struct Level {
    n: Vec3,
    c: [f64; 2],
    reach: f64,
    deviation: f64,
}

impl Cutter<'_> {
    /// The level function for the screw `m` of the line `origin + s direction` over the
    /// places `v`, its rows at 0 and 1 (module docs); `None` for a cone outside the cases taken.
    fn level(
        &self,
        m: &Screw,
        (origin, direction): (Point3, Vec3),
        v: [f64; 2],
        tol: f64,
    ) -> Option<Level> {
        match *self {
            Self::Plane { plane, .. } => {
                let (n, p0) = (plane.frame().z().as_vec(), plane.frame().origin());
                let c = n.dot(p0.to_vec());
                Some(Level {
                    n,
                    c: [-c, -c],
                    reach: p0.to_vec().length(),
                    deviation: 0.0,
                })
            }
            Self::Cone { rev, r, k, .. } => {
                let [h0, h1] = rev.heights;
                // One nappe over the face: its radius above nought at both heights; its
                // angles a whole turn or a wedge (`Cutter::sides`).
                if !(across(&rev).is_some() && r + k * h0 > 0.0 && r + k * h1 > 0.0) {
                    return None;
                }
                // The cone's axis against the screw's: a thousandth of the tolerance over the
                // reach (as the cylinder's, `screw.rs`).
                let (o, z) = (m.origin(), m.axis().as_vec());
                let w = o - rev.axes.o;
                let reach = rev.reach + w.length();
                let off = (w - rev.axes.z * w.dot(rev.axes.z)).length();
                let tilt = rev.axes.z.cross(z).length();
                if !(off <= 1e-3 * tol && tilt * reach <= 1e-3 * tol) {
                    return None;
                }
                let misaligned = off + tilt * reach;
                // The profile's distance from the screw's axis, affine in `s` where the line
                // lies in a half plane through the axis: `|a + (s - mid) b|` against
                // `|a| + (s - mid) beta`, `a` at the window's middle. The rows lie at the ends
                // of the wall's range, and one of them may be on the axis or beyond it where
                // the window is not: its constant is then the affine function's value there,
                // nought or less, and no distance.
                let radial = |x: Vec3| x - z * x.dot(z);
                let mid = 0.5 * (v[0] + v[1]);
                let (a, b) = (radial(origin + direction * mid - o), radial(direction));
                let rho = a.length();
                if !(rho > 0.0) {
                    return None;
                }
                let beta = b.dot(a) / rho;
                let across = (b - a * (beta / rho)).length();
                let affine = |x: f64| rho + (x - mid) * beta;
                let least = affine(v[0]).min(affine(v[1]));
                if !(least > 0.0) {
                    return None;
                }
                let half = 0.5 * (v[1] - v[0]).abs();
                let bend = (half * across) * (half * across) / (2.0 * least);
                // `f = (rho - r - k h) / sqrt(1 + k^2)`, `h = z_c . (X - o_c)`.
                let s = 1.0 / (1.0 + k * k).sqrt();
                let zc = rev.axes.z;
                let base = k * zc.dot(rev.axes.o.to_vec()) - r;
                Some(Level {
                    n: zc * (-k * s),
                    c: [s * (affine(0.0) + base), s * (affine(1.0) + base)],
                    reach,
                    deviation: bend + 2.0 * misaligned,
                })
            }
            // Not affine in `s`: `screw_cross` cuts it.
            Self::Cylinder { .. } => None,
        }
    }

    /// The cutter's unit normal at its point nearest `p`.
    pub(super) fn normal(&self, p: Point3, n: Vec3) -> Option<Vec3> {
        match *self {
            Self::Plane { .. } => Some(n),
            Self::Cone { cone, .. } => match cone.closest(p) {
                scx_surface::Closest::One(foot) => Some(cone.normal(foot.at)?.as_vec()),
                _ => None,
            },
            Self::Cylinder { cylinder, .. } => match cylinder.closest(p) {
                scx_surface::Closest::One(foot) => Some(cylinder.normal(foot.at).as_vec()),
                _ => None,
            },
        }
    }

    /// The sides the curves are clipped by, widened by `slack`: a plane extent's four; a
    /// cone's two heights and, on a wedge, the two half planes through the axis at its ends,
    /// each linear in the point as a plane's side is. A wedge of less than half a turn is
    /// both half planes, a wider one either (`sin(phi - a0) >= 0` or `sin(a1 - phi) >= 0` at
    /// the angle `phi`: their union is the angles from `a0` to `a1` when `a1 - a0` is half a
    /// turn or more).
    pub(super) fn sides(&self, slack: f64) -> Sides {
        match *self {
            Self::Plane { plane, pe } => {
                let f = plane.frame();
                let (x, y) = (f.x().as_vec(), f.y().as_vec());
                Sides {
                    o: f.origin(),
                    all: vec![
                        (x, pe.min().x - slack, 1.0),
                        (x, pe.max().x + slack, -1.0),
                        (y, pe.min().y - slack, 1.0),
                        (y, pe.max().y + slack, -1.0),
                    ],
                    any: Vec::new(),
                }
            }
            Self::Cone { rev, .. } | Self::Cylinder { rev, .. } => {
                let [h0, h1] = rev.heights;
                let z = rev.axes.z;
                let mut all = vec![(z, h0.min(h1) - slack, 1.0), (z, h0.max(h1) + slack, -1.0)];
                let mut any = Vec::new();
                let wedge = |[p0, p1]: [f64; 2]| {
                    let (x, y) = (rev.axes.x, rev.axes.y);
                    let (s0, c0) = scx_num::fmath::sin_cos(p0);
                    let (s1, c1) = scx_num::fmath::sin_cos(p1);
                    [
                        (y * c0 - x * s0, -slack, 1.0),
                        (x * s1 - y * c1, -slack, 1.0),
                    ]
                };
                match across(&rev) {
                    Some(Across::Narrow(ends)) => all.extend(wedge(ends)),
                    Some(Across::Wide(ends)) => any.extend(wedge(ends)),
                    Some(Across::Whole) | None => {}
                }
                Sides {
                    o: rev.axes.o,
                    all,
                    any,
                }
            }
        }
    }
}

/// One side `(e, at, sg)`: inside where `sg ((p - o) . e - at) >= 0` about [`Sides::o`].
type Side = (Vec3, f64, f64);

/// The region the curves are clipped to: inside every side of `all` and, if `any` holds
/// sides, inside at least one of them.
pub(super) struct Sides {
    o: Point3,
    all: Vec<Side>,
    any: Vec<Side>,
}

impl Sides {
    fn inside(&self, p: Point3, &(e, at, sg): &Side) -> bool {
        sg * ((p - self.o).dot(e) - at) >= 0.0
    }

    fn holds(&self, p: Point3) -> bool {
        self.all.iter().all(|s| self.inside(p, s))
            && (self.any.is_empty() || self.any.iter().any(|s| self.inside(p, s)))
    }

    /// Every side, for their roots along a curve.
    fn every(&self) -> impl Iterator<Item = &Side> {
        self.all.iter().chain(&self.any)
    }

    /// The sides `p` is past: those of `all` it is outside, and all of `any` when it is
    /// outside each.
    fn past(&self, p: Point3) -> Vec<Side> {
        let mut out: Vec<Side> = self
            .all
            .iter()
            .filter(|s| !self.inside(p, s))
            .copied()
            .collect();
        if !self.any.is_empty() && !self.any.iter().any(|s| self.inside(p, s)) {
            out.extend(&self.any);
        }
        out
    }
}

/// A cone face's angles about its axis.
#[derive(Clone, Copy)]
enum Across {
    /// A whole turn: no side across.
    Whole,
    /// A wedge of less than half a turn, from `a0` to `a1`.
    Narrow([f64; 2]),
    /// A wedge of half a turn or more, short of a whole one.
    Wide([f64; 2]),
}

/// A cone face's angles about its axis as the curves are clipped across them; `None` for
/// angles running backwards (the general way).
fn across(rev: &Revolution) -> Option<Across> {
    let [a0, a1] = rev.around;
    let scale = 1.0 + a0.abs().max(a1.abs());
    if a1 - a0 >= TAU - 1e-12 * scale {
        Some(Across::Whole)
    } else if a1 > a0 && a1 - a0 < 0.5 * TAU {
        Some(Across::Narrow([a0, a1]))
    } else if a1 > a0 {
        Some(Across::Wide([a0, a1]))
    } else {
        None
    }
}

/// The wall `wall` over `we` cut by `cutter` within `tol` mm (module docs).
fn cut(
    wall: &Procedural,
    we: &Extent2d,
    cutter: Cutter<'_>,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    let Definition::Sweep(sweep) = wall.definition() else {
        return None;
    };
    let Motion::Screw(m) = sweep.motion() else {
        return None;
    };
    let generator = sweep.generator();
    if let Generator::Meridian { radial, fit, .. } = &generator {
        // A meridian wall is taken against a plane through the axis only.
        let Cutter::Plane { plane, pe } = cutter else {
            return None;
        };
        let bound = sweep.section_bound()?;
        let site = Site {
            wall,
            we,
            range: sweep.range(),
        };
        return meridian(site, (m, *radial, fit, bound), plane, pe, tol, order);
    }
    let Generator::Line { origin, direction } = generator else {
        return None;
    };
    if m.law().is_some() || !(tol > 0.0) {
        return None;
    }
    let range = sweep.range();
    let (v0, v1) = (we.min().y.max(range.min()), we.max().y.min(range.max()));
    let turn = m.turn();
    let (u0, u1) = (we.min().x.max(turn.min()), we.max().x.min(turn.max()));
    if !(v1 > v0 && u1 > u0) {
        return None;
    }
    let line = Ruled::new(origin, direction, range);
    // The window's ends as places between the rows.
    let (s0, s1) = (line.place(v0), line.place(v1));
    let level = cutter.level(m, line.across(), [s0, s1], tol)?;
    let n = level.n;
    let rows = line.rows(m)?;
    let spans = spans_of(&rows, n, level.c)?;
    // The rounding of the rows' points and of the cutter's offset: what a value tested
    // against zero carries. The rows turn their points by the angle itself, rounded to its
    // own size, so a point at the angle `t` stands off by up to `|t|` roundings of its
    // reach: a ruling a hundred turns on is in the plane only to that (row PF3298). Whether a
    // whole ruling lies in the cutter is asked here only: `screw_cross` has no such question,
    // and leaves this to the wall's own bound.
    let reach = line.reach([v0, v1], level.reach)
        // The rows turn about the screw's origin and rise `pitch / tau` per radian, both
        // sizes they round at (row PF3364): an axis far from the origin, or a long lead.
        + m.origin().to_vec().length()
        + m.pitch().abs() / TAU;
    let rounding = rounding_at(reach) * (1.0 + u0.abs().max(u1.abs()));
    if !(wall.bound() + rounding + level.deviation <= tol) {
        return None;
    }
    let ctx = Ctx {
        spans: &spans,
        rows: &rows,
        line,
        v: [s0, s1],
        wall,
        n,
        offset: level.c,
        deviation: level.deviation,
        lift: (m.axis().as_vec(), m.approx()),
        slack: tol - (wall.bound() + rounding + level.deviation),
        ext: Extent {
            cutter,
            tol,
            rounding,
        },
        order,
    };
    // Apart: every patch point farther than the tolerance (and the net's bound, and the
    // level's deviation) on one side.
    let far = tol + wall.bound() + level.deviation;
    if [s0, s1].iter().all(|&s| ctx.clear(s, far, 1.0))
        || [s0, s1].iter().all(|&s| ctx.clear(s, far, -1.0))
    {
        return Some(Intersection::Empty);
    }
    let (cuts, rulings) = ctx.breakpoints(u0, u1)?;
    let (mut curves, mut points) = (Vec::new(), Vec::new());
    for &t in &rulings {
        ctx.ruling(t, t < u1, &mut curves, &mut points)?;
    }
    for w in cuts.windows(2) {
        let &[a, b] = w else {
            continue;
        };
        let mid = 0.5 * (a + b);
        let (q0, q1) = (ctx.q_at(s0, mid)?, ctx.q_at(s1, mid)?);
        if !(q0 * q1 < 0.0) {
            continue;
        }
        let ends = [rulings.contains(&a), rulings.contains(&b)];
        ctx.curve([a, b], ends, &mut curves)?;
    }
    // Nothing inside both extents: the general intersector decides.
    if curves.is_empty() {
        return None;
    }
    Some(Intersection::Pieces { curves, points })
}

/// The rounding a value tested against zero carries, for points within `reach` of the
/// origin: a few dozen operations on them, each rounding once.
fn rounding_at(reach: f64) -> f64 {
    64.0 * f64::EPSILON * reach
}

/// `2 pi` enclosed.
fn tau() -> Ivl {
    Ivl::from(TAU).join_padded(Ivl::from(TAU), TAU * f64::EPSILON)
}

/// A meridian wall over its window: the surface, its uv extent and its generator's range.
#[derive(Clone, Copy)]
struct Site<'a> {
    wall: &'a Procedural,
    we: &'a Extent2d,
    range: Extent1d,
}

/// A plane through the screw's axis against a wall whose generator is a meridian section
/// `(screw, radial, fit, bound)` (module docs, "Meridian walls"): the fit placed at each turn
/// in the wall's window where the section's half-plane is one of the plane's. `None` (the
/// general way) for a law, a plane not through the axis to the rounding, a section reaching
/// the axis, a placement within the slack of the window's ends, or no curve inside both
/// extents.
fn meridian(
    site: Site<'_>,
    (m, radial, fit, bound): (&Screw, UnitVec3, &NurbsCurve<3>, f64),
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    let Site { wall, we, range } = site;
    if m.law().is_some() || !(tol > 0.0) {
        return None;
    }
    let (o, k, e) = (m.origin(), m.axis().as_vec(), radial.as_vec());
    let (n, p0) = (plane.frame().z().as_vec(), plane.frame().origin());
    let pts: Vec<Point3> = fit
        .points()
        .iter()
        .map(|&p| Point3::from_array(p))
        .collect();
    // The section lies in the half-plane along `e`, its radius at least its distance along
    // `e`: at least the control points' least, less the fit's bound (a B-spline lies in
    // their hull).
    let least = pts
        .iter()
        .map(|&p| (p - o).dot(e))
        .fold(f64::INFINITY, f64::min)
        - bound;
    let far = pts
        .iter()
        .map(|&p| (p - o).length())
        .fold(0.0_f64, f64::max)
        + bound;
    let lambda = m.pitch() / TAU;
    if !(least > lambda.abs() && far.is_finite()) {
        return None;
    }
    // The plane stands at most `dev` from the plane through the axis with its normal's part
    // square to the axis, over the section's reach.
    let dev = n.dot(k).abs() * far + n.dot(o - p0).abs();
    let rounding = rounding_at(o.to_vec().length().max(p0.to_vec().length()) + far);
    if !(dev <= rounding) {
        return None;
    }
    // Moving the plane by `dev` moves its crossing with the wall by at most `dev / sin`, the
    // angle between them: the wall's normal is square to `S_theta = r t + lambda k` (`t` the
    // plane's normal there), so its part along `t` is at most `|lambda| / r`.
    let tilt = dev / (1.0 - (lambda / least) * (lambda / least)).sqrt();
    let turn = m.turn();
    let (ua, ub) = (we.min().x.max(turn.min()), we.max().x.min(turn.max()));
    let (w0, w1) = (we.min().y.max(range.min()), we.max().y.min(range.max()));
    if !(ub > ua && w1 > w0) {
        return None;
    }
    let (ta, tb) = (m.turn_over(ua).lo, m.turn_over(ub).hi);
    // A turn this far from a window's end moves every point of the section by the tolerance.
    let slack = tol / least;
    let lift = |x: Vec3| x.map(Ivl::from);
    let (ki, ei) = (lift(k), lift(e));
    let across = lift(n).cross(ki);
    let ext = Extent {
        cutter: Cutter::Plane { plane, pe },
        tol,
        rounding,
    };
    let mut curves = Vec::new();
    for half in [across, across * Ivl::from(-1.0)] {
        // The turn taking `e` onto this half-plane.
        let theta = <Ivl as Trig>::atan2(half.dot(ki.cross(ei)), half.dot(ei));
        if !(theta.hi - theta.lo < PI) {
            return None;
        }
        let first = ((ta - slack - theta.hi) / TAU).ceil();
        let last = ((tb + slack - theta.lo) / TAU).floor();
        if !(last - first <= MAX_TURNS) {
            return None;
        }
        let mut j = first;
        while j <= last {
            let at = theta + tau() * Ivl::from(j);
            j += 1.0;
            if at.hi < ta - slack || at.lo > tb + slack {
                continue;
            }
            if !(at.lo >= ta + slack && at.hi <= tb - slack) {
                return None;
            }
            let placed = Placed::new(m, (o, ki), fit, &pts, at)?;
            let near = bound + placed.width + tilt;
            placed.pieces(&ext, wall, (w0, w1), (n, near), order, &mut curves)?;
        }
    }
    if curves.is_empty() {
        return None;
    }
    Some(Intersection::Pieces {
        curves,
        points: Vec::new(),
    })
}

/// The fit placed at a turn: turned about the axis and lifted, its control points enclosed
/// over the turn's interval and taken at their middles.
struct Placed {
    curve: NurbsCurve<3>,
    /// The net's parameter at the turn.
    u: f64,
    /// How far the placed fit may stand from the fit placed at any turn in the interval.
    width: f64,
}

impl Placed {
    /// The fit `fit` (control points `pts`) of the screw `m` (origin and axis `(o, k)`)
    /// placed at the turn `at`, widened to hold the definition's turn at the net's parameter
    /// there; `None` where a value is not finite.
    fn new(
        m: &Screw,
        (o, k): (Point3, Vec3<Ivl>),
        fit: &NurbsCurve<3>,
        pts: &[Point3],
        at: Ivl,
    ) -> Option<Self> {
        let u = m.param_at(at.mid());
        let theta = at.hull(m.turn_over(u));
        let lambda = Ivl::from(m.pitch()) / tau();
        let (s, c) = <Ivl as Trig>::sin_cos(theta);
        let oi = o.map(Ivl::from);
        let mut width = 0.0_f64;
        let mut placed = Vec::with_capacity(pts.len());
        for &p in pts {
            let d = p.map(Ivl::from) - oi;
            let z = d.dot(k);
            let r = d - k * z;
            let q = oi + k * (z + lambda * theta) + r * c + k.cross(r) * s;
            let [x, y, w] = [q.x, q.y, q.z];
            let span = Ivl::from(x.hi - x.lo) * Ivl::from(x.hi - x.lo)
                + Ivl::from(y.hi - y.lo) * Ivl::from(y.hi - y.lo)
                + Ivl::from(w.hi - w.lo) * Ivl::from(w.hi - w.lo);
            width = width.max(span.sqrt().hi);
            placed.push([x.mid(), y.mid(), w.mid()]);
        }
        if !(width.is_finite() && u.is_finite()) {
            return None;
        }
        let curve = NurbsCurve::new(fit.knot_vector().clone(), placed, None).ok()?;
        Some(Self { curve, u, width })
    }

    /// The pieces of the placed section over `w` inside the plane's extent, run along the
    /// pair's sense, with their pcurves: on the wall the line `(u, v)`, on the plane its own
    /// chart of the curve; each standing within `near` of the true section (the plane's
    /// normal `n`).
    fn pieces(
        &self,
        ext: &Extent<'_>,
        wall: &Procedural,
        (w0, w1): (f64, f64),
        (n, near): (Vec3, f64),
        order: Order,
        out: &mut Vec<IntersectionCurve>,
    ) -> Option<()> {
        let curve = &self.curve;
        let d = curve.domain();
        let homogeneous: Vec<[f64; 4]> = curve
            .points()
            .iter()
            .map(|p| [p[0], p[1], p[2], 1.0])
            .collect();
        let (plane, _) = ext.plane()?;
        let (on_plane, _) = on_plane(plane, &homogeneous, curve.knot_vector().clone())?;
        let on_wall = NurbsCurve::new(
            KnotVector::new(1, vec![d.min(), d.min(), d.max(), d.max()]).ok()?,
            vec![[self.u, d.min()], [self.u, d.max()]],
            None,
        )
        .ok()?;
        // One sense over the whole section: with the wall's normal `S_theta x S_w` and
        // `S_w = C'` in the plane, `(N x n) . C' = |C'|^2 (S_theta . n)`, and `S_theta . n` is
        // `+-r`, never nought.
        let mid = 0.5 * (w0 + w1);
        let nw = wall
            .normal(Point2::new(self.u, mid), [Approach::Above; 2])?
            .as_vec();
        let along = match order {
            Order::PlaneSecond => nw.cross(n),
            Order::PlaneFirst => n.cross(nw),
        };
        let [_, dc] = curve.derivs::<2>(mid, Approach::Above).ok()?;
        let forward = along.dot(Vec3::from_array(dc));
        if !(forward.abs() > 0.0) {
            return None;
        }
        let spans = ext.clip_curve(curve, [w0, w1])?;
        let (curve, [on_wall, on_plane]) = if forward > 0.0 {
            (curve.clone(), [on_wall, on_plane])
        } else {
            (curve.reversed(), [on_wall.reversed(), on_plane.reversed()])
        };
        let curve = Arc::new(curve);
        let on_wall = GivenPcurve {
            curve: on_wall,
            gap: Length::from_mm(wall.bound() + near),
        };
        let on_plane = GivenPcurve {
            curve: on_plane,
            gap: Length::from_mm(near + ext.rounding),
        };
        let pcurves = match order {
            Order::PlaneSecond => [Some(on_wall), Some(on_plane)],
            Order::PlaneFirst => [Some(on_plane), Some(on_wall)],
        };
        for [s0, s1] in spans {
            let span = if forward > 0.0 {
                Extent1d::new(s0, s1)?
            } else {
                Extent1d::new(-s1, -s0)?
            };
            out.push(IntersectionCurve {
                near: Length::from_mm(near),
                pcurves: pcurves.clone(),
                ..IntersectionCurve::new(Curve::Nurbs(curve.clone()), span, Contact::Transversal)
            });
        }
        Some(())
    }
}

/// The rows' spans with the cutter's scalars `g = n . X_h + c_row w` (`c` per row); `None`
/// where the rows do not split alike.
fn spans_of(rows: &[NurbsCurve<3>; 2], n: Vec3, c: [f64; 2]) -> Option<Vec<Span>> {
    let [so, sd] = rows.each_ref().map(bezier::bezier_spans);
    let (so, sd) = (so?, sd?);
    let knots: Vec<f64> = rows[0]
        .knot_vector()
        .breakpoints()
        .map(|(k, _)| k)
        .collect();
    if so.len() != sd.len() || knots.len() != so.len() + 1 {
        return None;
    }
    let mut out = Vec::with_capacity(so.len());
    for (i, (a, b)) in so.iter().zip(&sd).enumerate() {
        let a: [([f64; 3], f64); 3] = a.as_slice().try_into().ok()?;
        let b: [([f64; 3], f64); 3] = b.as_slice().try_into().ok()?;
        let g = |c: f64| move |(p, w): ([f64; 3], f64)| n.dot(Vec3::from_array(p)) + c * w;
        out.push(Span {
            t: [*knots.get(i)?, *knots.get(i + 1)?],
            go: a.map(g(c[0])),
            gd: b.map(g(c[1])),
            oh: a.map(|x| x.0),
            dh: b.map(|x| x.0),
            w: a.map(|x| x.1),
        });
    }
    out.iter()
        .zip(&sd)
        .all(|(s, b)| b.iter().map(|x| x.1).eq(s.w.iter().copied()))
        .then_some(out)
}

/// What the pieces of one pair share.
struct Ctx<'a> {
    spans: &'a [Span],
    rows: &'a [NurbsCurve<3>; 2],
    line: Ruled,
    /// The window along the line, as places between the rows ([`Ruled::place`]).
    v: [f64; 2],
    wall: &'a Procedural,
    /// The level function's normal part: the plane's normal.
    n: Vec3,
    /// Its constants on the rows at the places 0 and 1, and how far it may be off the cutter's
    /// distance ([`Level`]).
    offset: [f64; 2],
    deviation: f64,
    /// The screw's axis, and how far the net's lift along it is off the true one.
    lift: (Vec3, f64),
    /// What the tolerance leaves past the curves' own error (the net's bound, the rounding
    /// and the level's deviation): how far a curve's end may stand from the true one.
    slack: f64,
    ext: Extent<'a>,
    order: Order,
}

/// The cutter's extent a section is clipped to, the tolerance and the rounding its tests
/// carry.
#[derive(Clone, Copy)]
struct Extent<'a> {
    cutter: Cutter<'a>,
    tol: f64,
    rounding: f64,
}

impl Ctx<'_> {
    /// The span holding `t` and `t`'s place in it.
    fn locate(&self, t: f64) -> Option<(&Span, f64)> {
        let i = self.spans.partition_point(|s| s.t[1] < t);
        let s = self.spans.get(i.min(self.spans.len().checked_sub(1)?))?;
        Some((s, (t - s.t[0]) / (s.t[1] - s.t[0])))
    }

    /// The signed distance from the plane at `t` of the row at the place `v`.
    fn q_at(&self, v: f64, t: f64) -> Option<f64> {
        let (s, x) = self.locate(t)?;
        Some(at2(s.q(v), x) / at2(s.w, x))
    }

    /// Whether the row at the place `v` stands more than `far` from the plane on the side `sign` over
    /// the whole turn, by the Bernstein coefficients of `sign q - far w`.
    fn clear(&self, v: f64, far: f64, sign: f64) -> bool {
        self.spans.iter().all(|s| {
            let q = s.q(v);
            q.iter().zip(&s.w).all(|(&q, &w)| sign * q - far * w > 0.0)
        })
    }

    /// The parameters in `[u0, u1]` where the section meets a boundary row, in order (not
    /// the spans' ends alone: a piece runs on across them, so no piece ends where the faces
    /// have no point), and those where a whole ruling lies in the plane. `None` for a near
    /// ruling or a row lying in the plane.
    fn breakpoints(&self, u0: f64, u1: f64) -> Option<(Vec<f64>, Vec<f64>)> {
        let mut cuts = vec![u0, u1];
        // The spans' ends inside the window: a root at one is found by neither span (each
        // takes a root at its own end as on the plane), so each is tried as a place, and kept
        // only where a row or a ruling meets the plane there.
        let mut knots = Vec::new();
        for s in self.spans {
            let [ta, tb] = s.t;
            if tb <= u0 || ta >= u1 {
                continue;
            }
            for k in [ta, tb] {
                if k > u0 && k < u1 {
                    knots.push(k);
                }
            }
            for v in self.v {
                let q = s.q(v);
                if q.iter().all(|&x| x == 0.0) {
                    return None;
                }
                let roots = bernstein_roots(&q, 0.0, 1.0, RootLimits::DEFAULT);
                if !roots.isolated {
                    return None;
                }
                // Only where the row crosses the plane: a touch (a root of even
                // multiplicity, the row's point turning about through the plane's foot of the
                // axis) bounds no stretch of the section and is found only to the square root
                // of the rounding, as one root or a pair a hair apart. A side within the
                // rounding of the plane has no sign; a run of roots between two sides of one
                // sign is a touch, between opposite signs one crossing, its first root kept.
                let mut ends = vec![0.0];
                ends.extend(&roots.places);
                ends.push(1.0);
                let signs: Vec<f64> = ends
                    .windows(2)
                    .map(|e| {
                        let x = e
                            .first()
                            .zip(e.last())
                            .map_or(f64::NAN, |(a, b)| 0.5 * (a + b));
                        let (qx, wx) = (at2(q, x), at2(s.w, x));
                        if qx.abs() <= self.ext.rounding * wx {
                            0.0
                        } else {
                            qx.signum()
                        }
                    })
                    .collect();
                let mut crossing = Vec::new();
                let mut last = signs.first().copied().unwrap_or(0.0);
                let mut run: Option<f64> = None;
                for (&x, &after) in roots.places.iter().zip(signs.iter().skip(1)) {
                    run = run.or(Some(x));
                    if after == 0.0 {
                        continue;
                    }
                    // A run from a side on the plane (the span's start) needs no cut: the
                    // start is one.
                    if last != 0.0
                        && after != last
                        && let Some(first) = run
                    {
                        crossing.push(first);
                    }
                    last = after;
                    run = None;
                }
                for x in crossing {
                    let t = ta + x * (tb - ta);
                    if t > u0 && t < u1 {
                        cuts.push(t);
                    }
                }
            }
        }
        cuts.extend(&knots);
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        // A ruling in the plane is a root of both rows' functions, each found to its own
        // rounding: neighbouring places on the plane with the plane between them too are one
        // ruling, the first kept.
        let on = |t: f64| -> Option<[f64; 2]> {
            Some([
                self.q_at(self.v[0], t)?.abs(),
                self.q_at(self.v[1], t)?.abs(),
            ])
        };
        let mut kept: Vec<f64> = Vec::with_capacity(cuts.len());
        let mut rulings = Vec::new();
        for &t in &cuts {
            let [d0, d1] = on(t)?;
            let ruled = d0 <= self.ext.rounding && d1 <= self.ext.rounding;
            if ruled {
                if let (Some(&prev), Some(&last)) = (rulings.last(), kept.last())
                    && prev == last
                    && on(0.5 * (prev + t))?
                        .iter()
                        .all(|&d| d <= self.ext.rounding)
                {
                    continue;
                }
                rulings.push(t);
            } else if d0 <= self.ext.tol && d1 <= self.ext.tol {
                // A ruling within the tolerance of the plane, not on it: the general way.
                return None;
            } else if knots.contains(&t) && d0 > self.ext.rounding && d1 > self.ext.rounding {
                // Only a span's end: the piece runs on across it.
                continue;
            }
            kept.push(t);
        }
        // The window's far end stays its end.
        if let Some(last) = kept.last_mut()
            && *last < u1
        {
            if rulings.last() == Some(last) {
                *rulings.last_mut()? = u1;
            }
            *last = u1;
        }
        let cuts = kept;
        Some((cuts, rulings))
    }

    /// The direction the curves run along at `p` on the wall at its own `(t, v)`: `n_first x
    /// n_second`, the wall's normal read from the side `side` of `t`.
    fn along(&self, t: f64, v: f64, p: Point3, side: Approach) -> Option<Vec3> {
        let nw = self
            .wall
            .normal(Point2::new(t, v), [side, Approach::Above])?
            .as_vec();
        let nc = self.ext.cutter.normal(p, self.n)?;
        Some(match self.order {
            Order::PlaneSecond => nw.cross(nc),
            Order::PlaneFirst => nc.cross(nw),
        })
    }

    /// The plane and its extent, where the cutter is a plane.
    const fn plane(&self) -> Option<(&Plane, &Extent2d)> {
        self.ext.plane()
    }

    /// The row points at `t` from the side `side`.
    fn rows_at(&self, t: f64, side: Approach) -> Option<[Point3; 2]> {
        let [o, d] = self.rows.each_ref().map(|r| r.point(t, side));
        Some([Point3::from_array(o.ok()?), Point3::from_array(d.ok()?)])
    }

    /// The whole ruling at `t` (from the side `above` picks), cut at its branch point,
    /// each piece clipped to the plane's extent. The branch point, where the sections
    /// crossing the ruling meet it, is a `Tangent` point (the surfaces are tangent there),
    /// so the pieces ending at it end at a point of the pair.
    fn ruling(
        &self,
        t: f64,
        above: bool,
        out: &mut Vec<IntersectionCurve>,
        points: &mut Vec<IntersectionPoint>,
    ) -> Option<()> {
        // A whole ruling on a cone (a flank of the cone's own slope): the general way.
        let (plane, _) = self.plane()?;
        let side = if above {
            Approach::Above
        } else {
            Approach::Below
        };
        let [o, d] = self.rows_at(t, side)?;
        let [v0, v1] = self.v;
        let at = |v: f64| o + (d - o) * v;
        let ruling = d - o;
        // `(N x n) . r` (the curve's sense along the ruling `r`, `N = S_t x r` the wall's
        // normal there unscaled, the plane's `n`), affine in `v` as `S_t` is.
        let [od, dd] = self.rows.each_ref().map(|row| {
            row.derivs::<2>(t, side)
                .ok()
                .map(|[_, x]| Vec3::from_array(x))
        });
        let (od, dd) = (od?, dd?);
        let sense = match self.order {
            Order::PlaneSecond => 1.0,
            Order::PlaneFirst => -1.0,
        };
        let alpha = |v: f64| sense * (od + (dd - od) * v).cross(ruling).cross(self.n).dot(ruling);
        let (a0, a1) = (alpha(v0), alpha(v1));
        if !(a0.is_finite() && a1.is_finite()) || (a0 == 0.0 && a1 == 0.0) {
            return None;
        }
        let len = ruling.length() * (v1 - v0);
        let mut pieces = Vec::new();
        // The branch point where the sense turns; one within the tolerance of an end leaves
        // the other end's sense over the whole ruling.
        let vb = (a0.signum() != a1.signum()).then(|| v0 + (v1 - v0) * (a0 / (a0 - a1)));
        if let Some(vb) = vb {
            let p = at(vb);
            if self.ext.inside(p) {
                points.push(IntersectionPoint {
                    point: p,
                    contact: Contact::Tangent,
                    narrow: false,
                });
            }
        }
        match vb {
            Some(vb)
                if (vb - v0) / (v1 - v0) * len > self.ext.tol
                    && (v1 - vb) / (v1 - v0) * len > self.ext.tol =>
            {
                pieces.push(if a0 > 0.0 { [v0, vb] } else { [vb, v0] });
                pieces.push(if a1 > 0.0 { [vb, v1] } else { [v1, vb] });
            }
            Some(vb) => {
                let up = if (vb - v0) < (v1 - vb) { a1 } else { a0 } > 0.0;
                pieces.push(if up { [v0, v1] } else { [v1, v0] });
            }
            None => pieces.push(if a0 > 0.0 || a1 > 0.0 {
                [v0, v1]
            } else {
                [v1, v0]
            }),
        }
        for [va, vb] in pieces {
            let (pa, pb) = (at(va), at(vb));
            // The net's own ruling: off the wall by the net's bound, off the plane by the more of
            // its ends' distances.
            let normal = plane.frame().z().as_vec();
            let off = [pa, pb]
                .map(|p| (p - plane.frame().origin()).dot(normal).abs())
                .into_iter()
                .fold(self.wall.bound(), f64::max);
            let near = off + self.ext.rounding;
            for [s0, s1] in self.ext.clip_line(pa, pb)? {
                out.push(IntersectionCurve::beside(
                    Curve::Line(Line::through(pa, pb).ok()?),
                    Extent1d::new(s0, s1)?,
                    near,
                ));
            }
        }
        Some(())
    }

    /// Whether the section's piece over `[lo, hi]` of the span `s` lies within the slack of
    /// its end `keep` (0 at `lo`, 1 at `hi`) in 3D: every control point of the piece is, with
    /// its rounding, and the weights keep one sign, so the whole piece is (the convex hull).
    /// Dropping the piece then moves the curve's end by no more than the slack.
    fn hair(&self, s: &Span, [lo, hi]: [f64; 2], keep: usize) -> bool {
        let [ta, tb] = s.t;
        let x = [(lo - ta) / (tb - ta), (hi - ta) / (tb - ta)];
        let Some(part) = part_of(&s.quartic(), x, [false, false]) else {
            return false;
        };
        if !(part.iter().all(|p| p[3] > 0.0) || part.iter().all(|p| p[3] < 0.0)) {
            return false;
        }
        let at = |p: &[f64; 4]| Point3::new(p[0] / p[3], p[1] / p[3], p[2] / p[3]);
        let Some(end) = part.get(keep * part.len().saturating_sub(1)).map(at) else {
            return false;
        };
        part.iter()
            .all(|p| at(p).distance(end) + self.ext.rounding <= self.slack)
    }

    /// The section over `[a, b]`, where it lies inside the rows, as one rational quartic
    /// (cubic pieces raised where an end is a ruling's, `ends`), clipped to the plane's
    /// extent.
    fn curve(
        &self,
        [a, b]: [f64; 2],
        ends: [bool; 2],
        out: &mut Vec<IntersectionCurve>,
    ) -> Option<()> {
        // An end a hair short of a span's end (a row's crossing found by its span a few
        // thousand roundings before the station): taken at the station, so no span of the
        // curve is a sliver whose pieces read as a sharp turn. Only where the dropped piece
        // lies within the slack of the station ([`Ctx::hair`]): the end then stands within
        // the curve's error plus the slack, the tolerance, of the true end (row PF3083).
        let (mut a, mut b) = (a, b);
        let inside = |a: f64, b: f64| self.spans.iter().filter(move |s| s.t[1] > a && s.t[0] < b);
        if !ends[0]
            && let Some(s) = inside(a, b).next()
            && s.t[1] < b
            && self.hair(s, [a, s.t[1]], 1)
        {
            a = s.t[1];
        }
        if !ends[1]
            && let Some(s) = inside(a, b).next_back()
            && s.t[0] > a
            && self.hair(s, [s.t[0], b], 0)
        {
            b = s.t[0];
        }
        let mut pts: Vec<[f64; 4]> = Vec::new();
        let mut knots = vec![a; 5];
        // The pcurve on the wall, `(t, v(t))` (homogeneous `(t W, v W, W)`), a cubic per span.
        let mut on_wall: Vec<[f64; 4]> = Vec::new();
        let mut wall_knots = vec![a; 4];
        let pieces: Vec<&Span> = self
            .spans
            .iter()
            .filter(|s| s.t[1] > a && s.t[0] < b)
            .collect();
        let last = pieces.len().checked_sub(1)?;
        let (mut sign, mut wall_sign) = (0.0, 0.0);
        // How far the pieces as written stand from the net at their pcurves and off the level
        // function: each weight is small near a ruling in the cutter, and what the coefficients
        // are rounded by is divided by it ([`screw_gap`]).
        let (mut off_net, mut off_level) = (0.0_f64, 0.0_f64);
        for (i, s) in pieces.iter().enumerate() {
            let [ta, tb] = s.t;
            let (lo, hi) = (a.max(ta), b.min(tb));
            let x = [(lo - ta) / (tb - ta), (hi - ta) / (tb - ta)];
            // A ruling at an end: every coordinate vanishes there; divide by `t - t*`.
            let ruled = [i == 0 && ends[0], i == last && ends[1]];
            let part = part_of(&s.quartic(), x, ruled)?;
            let wall = part_of(&s.pcurve(self.line.range), x, ruled)?;
            if sign == 0.0 {
                sign = part.iter().map(|p| p[3]).sum::<f64>().signum();
                wall_sign = wall.iter().map(|p| p[3]).sum::<f64>().signum();
            }
            if !part.iter().all(|p| sign * p[3] > 0.0)
                || !wall.iter().all(|p| wall_sign * p[3] > 0.0)
            {
                return None;
            }
            let skip = usize::from(i > 0);
            let part = part.iter().map(|p| p.map(|x| sign * x));
            let wall = wall.iter().map(|p| p.map(|x| wall_sign * x));
            pts.extend(part.skip(skip));
            on_wall.extend(wall.skip(skip));
            // Read as they are stored: a piece starts at the last one's end point.
            let under = Under {
                rows: [&s.oh, &s.dh],
                w: &s.w,
                t: s.t,
                part: [lo, hi],
                v: [self.line.range.min(), self.line.range.length()],
            };
            let off = screw_gap::off(
                pts.last_chunk()?,
                on_wall.last_chunk()?,
                &under,
                (self.n, self.offset),
            )?;
            off_net = off_net.max(off.wall);
            off_level = off_level.max(off.level);
            knots.extend([hi; 4]);
            wall_knots.extend([hi; 3]);
        }
        knots.push(b);
        // The curve on a parameter of about its length, not the wall's turn: a piece
        // crossing the wall near a ruling spans a sliver of turn, and its speed in the turn
        // would be as large as that sliver is small (the same curve, the knots mapped
        // affinely: each span's Bezier piece is unchanged).
        let length: f64 = pts
            .windows(2)
            .map(|w| match w {
                [p, q] => {
                    let at = |x: &[f64; 4]| Point3::new(x[0] / x[3], x[1] / x[3], x[2] / x[3]);
                    at(p).distance(at(q))
                }
                _ => 0.0,
            })
            .sum();
        if !(length > 0.0 && length.is_finite()) {
            return None;
        }
        let scale = length / (b - a);
        let knots: Vec<f64> = knots.iter().map(|&k| (k - a) * scale).collect();
        wall_knots.push(b);
        let wall_knots: Vec<f64> = wall_knots.iter().map(|&k| (k - a) * scale).collect();
        let weights: Vec<f64> = pts.iter().map(|p| p[3]).collect();
        let weighted: Vec<[f64; 3]> = pts.iter().map(|p| [p[0], p[1], p[2]]).collect();
        let rounding = self.ext.rounding;
        // The pcurves' gaps, with the rounding of reading the curves at a parameter: the wall's
        // lands on the net near the curve's point, the net within its bound of the definition;
        // the plane's is the plane's own chart of the curve (a cone's is not given: module docs).
        let wall_gap = self.wall.bound() + off_net + rounding;
        let on_plane = match self.plane() {
            Some((plane, _)) => {
                let (chart, points) =
                    on_plane(plane, &pts, KnotVector::new(4, knots.clone()).ok()?)?;
                Some((
                    chart,
                    screw_gap::off_plane(plane, &pts, &points)? + rounding,
                ))
            }
            None => None,
        };
        // How far the curve stands from the two surfaces. From the cone: what the level function
        // reads at the curve, which is off the cone's distance by its deviation and by how far
        // the curve stands from the wall's own profile.
        let near = match &on_plane {
            Some((_, gap)) => wall_gap.max(*gap),
            None => wall_gap + off_level + self.deviation,
        };
        if !(near <= self.ext.tol) {
            return None;
        }
        let to_branch = on_plane
            .as_ref()
            .and_then(|(_, gap)| self.to_branch(&pieces, off_net + rounding, *gap));
        let curve =
            NurbsCurve::from_homogeneous(KnotVector::new(4, knots).ok()?, weighted, weights)
                .ok()?;
        let on_wall = NurbsCurve::from_homogeneous(
            KnotVector::new(3, wall_knots).ok()?,
            on_wall.iter().map(|p| [p[0], p[1]]).collect(),
            on_wall.iter().map(|p| p[3]).collect(),
        )
        .ok()?;
        // The direction at the middle: one sense over the whole piece, as the section
        // branches only at rulings.
        let mid = 0.5 * (a + b);
        let [p, dp] = curve.derivs::<2>((mid - a) * scale, Approach::Above).ok()?;
        let (p, dp) = (Point3::from_array(p), Vec3::from_array(dp));
        let [o, d] = self.rows_at(mid, Approach::Above)?;
        let r = d - o;
        let v = self.line.at((p - o).dot(r) / r.dot(r));
        let forward = self.along(mid, v, p, Approach::Above)?.dot(dp);
        if !(forward.abs() > 0.0) {
            return None;
        }
        let spans = self.ext.clip_curve(&curve, [0.0, (b - a) * scale])?;
        let (curve, on_wall, on_plane) = if forward > 0.0 {
            (curve, on_wall, on_plane)
        } else {
            (
                curve.reversed(),
                on_wall.reversed(),
                on_plane.map(|(c, gap)| (c.reversed(), gap)),
            )
        };
        let curve = Arc::new(curve);
        let on_wall = Some(GivenPcurve {
            curve: on_wall,
            gap: Length::from_mm(wall_gap),
        });
        let on_plane = on_plane.map(|(curve, gap)| GivenPcurve {
            curve,
            gap: Length::from_mm(gap),
        });
        let pcurves = match self.order {
            Order::PlaneSecond => [on_wall, on_plane],
            Order::PlaneFirst => [on_plane, on_wall],
        };
        for [s0, s1] in spans {
            let span = if forward > 0.0 {
                Extent1d::new(s0, s1)?
            } else {
                Extent1d::new(-s1, -s0)?
            };
            out.push(IntersectionCurve {
                pcurves: pcurves.clone(),
                to_branch,
                ..IntersectionCurve::beside(Curve::Nurbs(curve.clone()), span, near)
            });
        }
        Some(())
    }

    /// How far a plane's section over `pieces` stands at most from the true one (module docs, "How
    /// far off the true section"): `off_net` mm from the net at its pcurve, `off_plane` from the
    /// plane. `None` where a ruling may run along the plane.
    fn to_branch(&self, pieces: &[&Span], off_net: f64, off_plane: f64) -> Option<Length> {
        const UP: f64 = 1.0 + 64.0 * f64::EPSILON;
        let (k, lift) = self.lift;
        let (o, d) = (self.line.ends[0], self.line.ends[1]);
        let long = (d - o).length();
        // The rulings' slope against the axis, the same at every turn, and against the plane.
        let (up, nk) = ((d - o).dot(k) / long, self.n.dot(k));
        let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
        for s in pieces {
            for ((&go, &gd), &w) in s.go.iter().zip(&s.gd).zip(&s.w) {
                let (x, e) = ((gd - go) / (w * long), self.ext.rounding / (w * long));
                (least, most) = (least.min(x - e), most.max(x + e));
            }
        }
        if !(least > 0.0 || most < 0.0) {
            return None;
        }
        let along = [least, most]
            .map(|s| {
                let x = nk / s - up;
                (x * x + (1.0 - up * up).max(0.0)).sqrt()
            })
            .into_iter()
            .fold(0.0, f64::max);
        let rest = (self.wall.bound() - lift).max(0.0) + off_net;
        let off = lift * along + (rest + off_plane) / least.abs().min(most.abs()) + rest;
        let off = off * UP + 64.0 * f64::EPSILON * lift;
        off.is_finite().then(|| Length::from_mm(off))
    }
}

impl Extent<'_> {
    /// The plane and its extent, where the cutter is a plane.
    const fn plane(&self) -> Option<(&Plane, &Extent2d)> {
        match self.cutter {
            Cutter::Plane { plane, pe } => Some((plane, pe)),
            Cutter::Cone { .. } | Cutter::Cylinder { .. } => None,
        }
    }

    /// The span of `[0, 1]` of the segment `pa -> pb` inside the plane's extent widened by
    /// `slack` on every side; `None` for none of length.
    fn clip_line_by(&self, pa: Point3, pb: Point3, slack: f64) -> Option<[f64; 2]> {
        let (plane, pe) = self.plane()?;
        let (a, b) = (local(plane, pa), local(plane, pb));
        let lo = [pe.min().x, pe.min().y];
        let hi = [pe.max().x, pe.max().y];
        let (mut s0, mut s1) = (0.0_f64, 1.0_f64);
        for (((&ak, &bk), &lk), &hk) in a.iter().zip(&b).zip(&lo).zip(&hi) {
            let d = bk - ak;
            let (l, h) = (lk - slack, hk + slack);
            if d == 0.0 {
                if !(ak >= l && ak <= h) {
                    return None;
                }
                continue;
            }
            let (x, y) = ((l - ak) / d, (h - ak) / d);
            s0 = s0.max(x.min(y));
            s1 = s1.min(x.max(y));
        }
        (s1 > s0).then_some([s0, s1])
    }

    /// Whether `p` lies inside the plane's extent, within the tolerance.
    fn inside(&self, p: Point3) -> bool {
        self.clip_line_by(p, p, self.tol).is_some()
    }

    /// The span of `[0, 1]` of the segment `pa -> pb` inside the plane's extent itself, where
    /// the bits past its sides within the tolerance are margins ([`Extent::margin`]): one span or
    /// none, `None` for the general way.
    fn clip_line(&self, pa: Point3, pb: Point3) -> Option<Vec<[f64; 2]>> {
        let Some(wide) = self.clip_line_by(pa, pb, self.tol) else {
            return Some(Vec::new());
        };
        if let Some(core) = self.clip_line_by(pa, pb, 0.0) {
            // Ends past the extent's own sides are no section of the faces: cut back to them.
            self.trimmed(pa, pb, wide, core)?;
            return Some(vec![core]);
        }
        let [s0, s1] = wide;
        self.margin(pa + (pb - pa) * s0, pa + (pb - pa) * s1)?;
        Some(Vec::new())
    }

    /// The bits of the segment `pa -> pb` over `wide` outside `core` (the parts the
    /// tolerance alone holds inside the extent, past its sides): each dropped where it is no
    /// longer than twice the tolerance ([`Extent::margin`]), else the general way (`None`).
    fn trimmed(&self, pa: Point3, pb: Point3, wide: [f64; 2], core: [f64; 2]) -> Option<()> {
        let at = |s: f64| pa + (pb - pa) * s;
        self.margin(at(wide[0]), at(core[0]))?;
        self.margin(at(core[1]), at(wide[1]))
    }

    /// A piece lying inside the plane's extent only by the tolerance (none of it inside the
    /// extent itself), from `p0` to `p1`: no section of the faces, dropped (`Some`) where it
    /// is no longer than twice the tolerance, so all of it lies within the tolerance of the
    /// side point it runs past, which the faces' own boundary points answer. A longer one
    /// runs along a side within the tolerance: the general way (`None`).
    fn margin(&self, p0: Point3, p1: Point3) -> Option<()> {
        (p0.distance(p1) <= 2.0 * self.tol).then_some(())
    }

    /// The spans of `[a, b]` where `curve` lies inside the plane's extent (within the
    /// tolerance): cut at the roots of each side's homogeneous function along it, the
    /// extent's own sides and the sides the tolerance out. A run is kept from where it first
    /// enters the extent itself to where it last leaves it, its bits past the sides margins;
    /// a run lying inside only by the tolerance is dropped or sent the general way
    /// ([`Extent::margin`]); `None` for the general way.
    fn clip_curve(&self, curve: &NurbsCurve<3>, ab: [f64; 2]) -> Option<Vec<[f64; 2]>> {
        clip_curve(&self.cutter, self.tol, self.rounding, curve, ab)
    }
}

/// The spans of `[a, b]` where `curve` lies inside `cutter`'s extent within `tol` (with
/// `rounding` the rounding of the curve's points), as [`Extent::clip_curve`]: `None` for the
/// general way.
pub(super) fn clip_curve(
    cutter: &Cutter<'_>,
    tol: f64,
    rounding: f64,
    curve: &NurbsCurve<3>,
    [a, b]: [f64; 2],
) -> Option<Vec<[f64; 2]>> {
    let margin = |p0: Point3, p1: Point3| (p0.distance(p1) <= 2.0 * tol).then_some(());
    let sides = |slack: f64| cutter.sides(slack);
    let (wide, core) = (sides(tol), sides(0.0));
    let o = core.o;
    let spans = bezier::bezier_spans(curve)?;
    let knots: Vec<f64> = curve.knot_vector().breakpoints().map(|(k, _)| k).collect();
    let mut cuts = vec![a, b];
    for (i, s) in spans.iter().enumerate() {
        let (ta, tb) = (*knots.get(i)?, *knots.get(i + 1)?);
        for &(e, at, _) in wide.every().chain(core.every()) {
            let c: Vec<f64> = s
                .iter()
                .map(|(p, w)| (Vec3::from_array(*p) - o.to_vec() * *w).dot(e) - at * w)
                .collect();
            let roots = bernstein_roots(&c, 0.0, 1.0, RootLimits::DEFAULT);
            for r in roots.places {
                let t = ta + r * (tb - ta);
                if t > a && t < b {
                    cuts.push(t);
                }
            }
        }
    }
    cuts.sort_by(f64::total_cmp);
    let point = |t: f64| curve.point(t, Approach::Above).ok().map(Point3::from_array);
    // Runs of spans inside the widened extent, each with the span of it from its first
    // to its last piece inside the extent itself, if any.
    let mut runs: Vec<([f64; 2], Option<[f64; 2]>)> = Vec::new();
    let mut open = false;
    for w in cuts.windows(2) {
        let &[s0, s1] = w else {
            continue;
        };
        if !(s1 > s0) {
            continue;
        }
        let p = point(0.5 * (s0 + s1))?;
        if !wide.holds(p) {
            open = false;
            continue;
        }
        let inner = core.holds(p).then_some([s0, s1]);
        match runs.last_mut() {
            Some((last, core)) if open && last[1] == s0 => {
                last[1] = s1;
                if let Some([_, b]) = inner {
                    *core = Some(core.map_or([s0, b], |[a, _]| [a, b]));
                }
            }
            _ => runs.push(([s0, s1], inner)),
        }
        open = true;
    }
    // A bit from `c` (on the extent) to `s` (past a side) is cut off where it is no
    // longer than the margin, or where `s` is a root of a side the tolerance out (not the
    // curve's own end) and the curve moves away from every side it is past at `s` all
    // the way from `c` ([`leaves`]): a crossing, not a run along the side.
    let cut_off = |c: f64, s: f64| -> Option<()> {
        let (pc, ps) = (point(c)?, point(s)?);
        if margin(pc, ps).is_some() {
            return Some(());
        }
        // Past a wide wedge's angles means past both its half planes, and leaving both.
        let past = core.past(ps);
        (s != a
            && s != b
            && !past.is_empty()
            && past
                .iter()
                .all(|&side| leaves(&spans, &knots, (o, side), [c, s]) == Some(true)))
        .then_some(())
    };
    let on_extent = sides(rounding);
    let mut out = Vec::with_capacity(runs.len());
    for ([s0, s1], inner) in runs {
        if let Some([c0, c1]) = inner {
            // Ends past the extent's own sides are no section of the faces: cut back to
            // them ([`Extent::margin`], or a crossing).
            cut_off(c0, s0)?;
            cut_off(c1, s1)?;
            // A piece inside no longer than the rounding at the curve's own end: that end
            // on a side (a wedge's angle met at the end of a turn), meeting the face there
            // alone, not a curve of its own.
            if (s0 == a || s1 == b) && point(c0)?.distance(point(c1)?) <= rounding {
                continue;
            }
            out.push([c0, c1]);
        } else if s0 == a && on_extent.holds(point(a)?) {
            // The curve's end on a side (to rounding), leaving the extent from it: it
            // meets the face at that end alone.
            cut_off(a, s1)?;
        } else if s1 == b && on_extent.holds(point(b)?) {
            cut_off(b, s0)?;
        } else {
            margin(point(s0)?, point(s1)?)?;
        }
    }
    Some(out)
}

/// The plane extent's local `(x, y)` of `p`.
fn local(plane: &Plane, p: Point3) -> [f64; 2] {
    let f = plane.frame();
    let w = p - f.origin();
    [w.dot(f.x().as_vec()), w.dot(f.y().as_vec())]
}

/// The plane's pcurve of the section with homogeneous points `pts` on the curve's `knots`:
/// the plane's uv of a point is affine in it, so the image of each homogeneous point
/// `(P w, w)` is `((P w - o w) . x, (P w - o w) . y, w)`. With the pcurve, its homogeneous points.
fn on_plane(
    plane: &Plane,
    pts: &[[f64; 4]],
    knots: KnotVector,
) -> Option<(NurbsCurve<2>, Vec<[f64; 2]>)> {
    let f = plane.frame();
    let (o, x, y) = (f.origin().to_vec(), f.x().as_vec(), f.y().as_vec());
    let weighted: Vec<[f64; 2]> = pts
        .iter()
        .map(|p| {
            let r = Vec3::new(p[0], p[1], p[2]) - o * p[3];
            [r.dot(x), r.dot(y)]
        })
        .collect();
    let weights = pts.iter().map(|p| p[3]).collect();
    let curve = NurbsCurve::from_homogeneous(knots, weighted.clone(), weights).ok()?;
    Some((curve, weighted))
}

/// Whether the curve with Bezier `spans` over the breakpoints `knots` moves strictly away
/// from the side `(e, at, sg)` of the plane frame at `o` (inside where
/// `sg ((p - o) . e - at) >= 0`) from `from` to `to`: the derivative of the side's signed
/// distance `h / w` (`h` the side's homogeneous function) has the numerator `h' w - h w'`,
/// whose Bernstein
/// coefficients over each piece of the bit all carry the sign of moving out. A sufficient
/// test, exact in the control data; `None` where a piece cannot be split.
fn leaves(
    spans: &[bezier::HomogeneousSpan<3>],
    knots: &[f64],
    (o, (e, at, sg)): (Point3, (Vec3, f64, f64)),
    [from, to]: [f64; 2],
) -> Option<bool> {
    let (lo, hi) = (from.min(to), from.max(to));
    // Moving with the parameter (`to > from`) out of the side: `sg (h / w)'` below zero.
    let out = if to > from { -sg } else { sg };
    for (i, span) in spans.iter().enumerate() {
        let (ta, tb) = (*knots.get(i)?, *knots.get(i + 1)?);
        if tb <= lo || ta >= hi {
            continue;
        }
        let hw: Vec<[f64; 2]> = span
            .iter()
            .map(|(p, w)| [(Vec3::from_array(*p) - o.to_vec() * *w).dot(e) - at * w, *w])
            .collect();
        let x = [(lo.max(ta) - ta) / (tb - ta), (hi.min(tb) - ta) / (tb - ta)];
        let part = bezier::part(&hw, x).ok()?;
        let n = part.len().checked_sub(1)?;
        if n == 0 {
            return Some(false);
        }
        let d: Vec<[f64; 2]> = part
            .windows(2)
            .map(|w| match w {
                [p, q] => [q[0] - p[0], q[1] - p[1]],
                _ => [0.0; 2],
            })
            .collect();
        // `h' w - h w'`: degree `n - 1` times degree `n`, in Bernstein form (the factor `n`
        // of the derivative dropped: only the signs are read).
        let m = product_matrix(n - 1, n).ok()?;
        for (k, row) in m.iter().enumerate() {
            let mut c = 0.0;
            for (j, &mk) in row.iter().enumerate() {
                let pk = k.checked_sub(j).and_then(|x| part.get(x));
                if let (Some(dj), Some(pk)) = (d.get(j), pk) {
                    c += mk * (dj[0] * pk[1] - pk[0] * dj[1]);
                }
            }
            if !(out * c > 0.0) {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// `p(s) / s` of a Bezier polynomial `p` with `p(0) = 0` (its first coefficient dropped):
/// `B_k^n(s) / s = n / k B_{k-1}^{n-1}(s)`.
fn divide_left(c: &[[f64; 4]]) -> Vec<[f64; 4]> {
    let n = c.len().saturating_sub(1) as f64;
    c.iter()
        .enumerate()
        .skip(1)
        .map(|(k, p)| p.map(|x| x * n / k as f64))
        .collect()
}

/// `p(s) / (1 - s)` of a Bezier polynomial `p` with `p(1) = 0` (its last coefficient
/// dropped): `B_k^n(s) / (1 - s) = n / (n - k) B_k^{n-1}(s)`.
fn divide_right(c: &[[f64; 4]]) -> Vec<[f64; 4]> {
    let n = c.len().saturating_sub(1);
    c.iter()
        .take(n)
        .enumerate()
        .map(|(k, p)| p.map(|x| x * n as f64 / (n - k) as f64))
        .collect()
}
