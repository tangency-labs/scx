// Written for solidcorex. Apache-2.0.
//! Two nearly equal cylinders whose axes are not parallel (row PF7179): radii and axes apart by
//! no more than two tolerances together ([`Pair::of`]; past it the general method traces
//! the pair). Their section as one explicit curve per branch, from axes square to each other
//! down to axes a hair of an angle apart. The equal pair whose axes meet ([`super::quadric`]) and the
//! tangent tee ([`super::nodal`]), whose branches cross, are asked first.
//!
//! **The section.** Let `n` be the axes' common normal, `d >= 0` the axes' distance along it
//! from `a` to `b`, `r_a <= r_b`, `c` and `s > 0` the cosine and the sine of the axes' angle.
//! From the foot of the common normal on `a`'s axis take `x` along `n`, `z` along `a`'s axis
//! and `y` square to both, the sense of `z` chosen so that the coordinate square to `b`'s
//! axis and `n` is `y' = c y + s z`. Then the two cylinders are `x^2 + y^2 = r_a^2` and
//! `(x - d)^2 + y'^2 = r_b^2`, and with
//!
//! `G(x) = (r_b - r_a) (r_b + r_a) + d (2 x - d)`
//!
//! the section is `y'^2 - y^2 = G(x)`, `z = (y' - c y) / s`. Every term is a product with a
//! difference of the inputs in it (the radii's, the axes' distance, the angle), so nothing
//! cancels however alike the two are: where `y` and `y'` have one sign, `y' - y` is read as
//! `G / (y' + y)`.
//!
//! **The branches.** `G` rises with `x`, and `G(r_a) >= 0` where the walls meet at all. If
//! `d <= r_b - r_a` it is nowhere negative: each sign of `y'` is a loop round `a`, `x = r_a cos
//! t`, `y = r_a sin t`. Else it changes sign at `x_0`, and the section is one loop of four arcs:
//! where `x >= x_0` the same two arcs, where `x <= x_0` one arc for each sign of `y`, on
//! `b`'s angle, `x = d + r_b cos t`, `y' = r_b sin t`. Each arc's root is the greater of `|y|`
//! and `|y'|`, so no arc folds in its own parameter.
//!
//! **Where the branches pass each other.** The walls' tangent planes agree nearest at `x = +-
//! r_a`, `y = 0`. The section is `s (p^2 - q^2) = G` in square coordinates `p`, `q` of the plane of
//! `y` and `z`, so the branches pass `2 sqrt(|G| / s)` apart ([`Pair::necks`] bounds it from below,
//! `d` bending `G`; [`Pair::node`] bounds from above how far the crossing lines stand from them).
//! Radii `1e-7` apart at `3.4e-4` rad pass 0.08 mm apart: two branches, not a node. A pair whose neck
//! is within the tolerance is not taken here.
//!
//! **Fitted and proved.** An arc is halved in its parameter; a part whose heights lie outside
//! both extents, by intervals, is dropped, and every other is one cubic with the section's
//! own points and unit tangents at its ends (C1 on the length). A cubic is kept where it is
//! proved within the goal: `F_a = x^2 + y^2 - r_a^2` and `D = y'^2 - y^2 - G(x)` along it are
//! sextics, bounded by their Bernstein coefficients. `|F_a| / r_a` bounds its distance `e`
//! from `a`. From the nearest point of `a`, run along `a` square to the section: `D` starts
//! within `E = |D| + g e + s e^2` of zero, `g >= |grad D|`, and changes at a rate of at least `K` (the
//! gradient's part in that direction, less what `a`'s turning over the cubic takes) with a
//! second derivative of at most `M = 2 s + g / r_a`; so for `r = 2 E / K`, if `2 M r <= K`,
//! `D` is zero within `r`. The section's point is within `e + r`, which the curve states as
//! its [`near`](super::IntersectionCurve::near).
//!
//! A curve is cut where it leaves the extents. An end cubic the cut leaves within a hair of a joint is
//! joined to its neighbour and proved again ([`Run::joined`]).

use std::sync::Arc;

use scx_algo::bernstein::{RootLimits, bernstein_roots, binomial};
use scx_curve::Curve;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::split;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::Closed;

use super::Contact::Transversal;
use super::clip::Clip;
use super::coaxial::{Form, Revolution};
use super::nodal::{cross_e, dot_e, places_rounded, triple};
use super::{Intersection, IntersectionCurve};

/// The least sine of the axes' angle at which bars a rounding apart are read as touching ([`Pair::stored`]).
const SHALLOW: f64 = 1.0 / 32.0;

/// The deepest halving of an arc: its parameter's last bit.
const DEPTH: u32 = 52;

/// The most parts of one loop, cubics and dropped ones: only a stop for halvings that do not end,
/// well past what a section takes. That grows with about the fourth root of the radius over the
/// goal: at the least resolution used, 1e-5, axes square to each other `1e-6` apart take 752 cubics at a radius of 5 and 5072 at
/// 5000, and the most of any pair proved up to a radius of 500,000 was 27,674. A pair sent away here
/// is traced by the general method, which can close a neck of 0.2 mm into a node (row PF10282).
// perf: the fit is 7 ms at 5072 cubics and 38 ms at 27,674.
const MOST: usize = 1 << 15;

/// The share of the tolerance, and of a neck, the curve may stand from the section.
pub(super) const SHARE: f64 = 1.0 / 16.0;

/// The most a cubic turns, in radians, the general method's own bound for a step
/// (`general::march`): a cubic's end curvature is off by 0.57 of the turn squared, and a blend
/// along the curve reads it.
pub(super) const TURN: f64 = 0.12;

/// The rounding of a value built from others by a few sums and products, as a share of their
/// sizes.
pub(super) const ROUND: f64 = 64.0 * f64::EPSILON;

/// The share of its neighbour's length under which a clipped end is joined to it. The joined cubic
/// stands off by the fourth power of its length: `1.004` times as far.
const STUB: f64 = 1e-3;

/// The share of the goal the cubics are first proved within, so that a joined one still is.
pub(super) const FIRST: f64 = 0.98;

/// Two cylinders in the axes of the module docs.
pub(super) struct Pair {
    o: Point3,
    /// The unit directions of `x`, `y` and `z`.
    axes: [Vec3; 3],
    /// The radii, the smaller first.
    r: [f64; 2],
    d: f64,
    s: f64,
    c: f64,
    /// `1 - c`, not by the difference.
    versed: f64,
    /// The heights `z` within which both extents lie.
    window: [f64; 2],
    /// How far a point's place in space may be off by rounding: the frame's own place and axes,
    /// the cubic's cuts and the spline's joints.
    rounding: f64,
    /// How far a point of the bisecting planes' sections may be off by the roundings of the
    /// planes' normals and of the axes' nearest point, each over `s`.
    tilt: f64,
    /// The gap up to which the walls are read as touching ([`places_rounded`]).
    placed: f64,
}

/// One arc of the section (module docs): on `a`'s angle with the sign of `y'`, or on `b`'s
/// with the sign of `y`, from `t[0]` to `t[1]`.
#[derive(Clone, Copy, Debug)]
struct Stretch {
    on_a: bool,
    sign: f64,
    t: [f64; 2],
}

/// A point of the section in the pair's axes, with its unit tangent the way the stretch runs.
#[derive(Clone, Copy, Debug)]
pub(super) struct Place {
    pub(super) p: [f64; 3],
    pub(super) d: [f64; 3],
}

/// One proved cubic: its control points in space, its ends in the pair's axes, its length.
#[derive(Clone, Debug)]
pub(super) struct Cubic {
    pub(super) p: Vec<[f64; 3]>,
    pub(super) ends: [Place; 2],
    pub(super) length: f64,
}

impl Cubic {
    /// The point at `t` of `[0, 1]`.
    pub(super) fn point(&self, t: f64) -> Option<Point3> {
        if t <= 0.0 {
            return self.p.first().map(|p| Point3::from_array(*p));
        }
        let (head, _) = split(&self.p, t).ok()?;
        head.last().map(|p| Point3::from_array(*p))
    }

    /// The part from `t0` to `t1`.
    fn between(&self, [t0, t1]: [f64; 2]) -> Option<Self> {
        let (head, _) = split(&self.p, t1).ok()?;
        let (_, p) = split(&head, t0 / t1).ok()?;
        // The ends in the pair's axes, by the same cubic there.
        let [from, to] = self.ends;
        let q = hermite(&from, &to)?.0;
        Some(Self {
            p,
            ends: [
                if t0 > 0.0 { place_on(&q, t0)? } else { from },
                if t1 < 1.0 { place_on(&q, t1)? } else { to },
            ],
            length: self.length * (t1 - t0),
        })
    }
}

/// A run of cubics joined end to end; `closed` when the last ends where the first starts.
pub(super) struct Run {
    pub(super) cubics: Vec<Cubic>,
    pub(super) closed: bool,
}

impl Run {
    /// The run's length.
    pub(super) fn length(&self) -> f64 {
        self.cubics.iter().map(|c| c.length).sum()
    }

    /// An end cubic a clip cut off within a hair of a joint joined to the one before it, and
    /// proved again: joints stand at quarter turns and their halves, where the rims of ordinary
    /// parts cross them, and a cubic `1e-15` long has no end tangent to read. `None` where the
    /// joined one is not `proved` within `goal`; `space` places a point of the pair's axes.
    pub(super) fn joined(
        &mut self,
        goal: f64,
        proved: impl Fn(&[[f64; 3]; 4]) -> Option<f64>,
        space: impl Fn([f64; 3]) -> [f64; 3],
    ) -> Option<()> {
        for last in [false, true] {
            let n = self.cubics.len();
            if self.closed || n < 2 {
                return Some(());
            }
            let i = if last { n - 2 } else { 0 };
            let (one, two) = (self.cubics.get(i)?, self.cubics.get(i + 1)?);
            let (stub, whole) = if last { (two, one) } else { (one, two) };
            if stub.length > STUB * whole.length {
                continue;
            }
            let ends = [one.ends[0], two.ends[1]];
            let (q, length) = hermite(&ends[0], &ends[1])?;
            if proved(&q)? > goal {
                return None;
            }
            *self.cubics.get_mut(i)? = Cubic {
                p: q.iter().map(|p| space(*p)).collect(),
                ends,
                length,
            };
            self.cubics.remove(i + 1);
        }
        Some(())
    }
}

impl Pair {
    /// The pair where both are cylinders whose axes' directions differ and whose walls, where they
    /// run alike (`x = +-r_a`, `y = 0`), stand within two tolerances of each other,
    /// `r_b - r_a + d` at most: the pairs taken here. `None` for any other.
    ///
    /// The general method tells branches that pass each other from a node by proving the walls
    /// apart between them, and proves two walls apart only past `tol + shift + delta`
    /// (`general::field`: the coincidence and the roundings of the form and the net), so within
    /// one tolerance it halves without end. The second is room for a cell to be proved over. A
    /// choice of method, not a proof that the branches part: at one neck the walls may touch
    /// however large the sum is (`d = r_b - r_a`).
    pub(super) fn of(ra: &Revolution, rb: &Revolution, tol: f64) -> Option<Self> {
        let (Form::Cylinder { r: r1 }, Form::Cylinder { r: r2 }) = (ra.form, rb.form) else {
            return None;
        };
        let (a, b, r) = if r1 <= r2 {
            (ra, rb, [r1, r2])
        } else {
            (rb, ra, [r2, r1])
        };
        // perf: most pairs end here, before the exact products.
        if r[1] - r[0] > 2.0 * tol {
            return None;
        }
        let (za, zb) = (a.axes.z, b.axes.z);
        // Read once each from exact products. At `s = 1e-5` a rounding of the normal would move the
        // axes' distance by `eps |o_b - o_a| / s`; near a right angle a cosine taken from the
        // sine is lost whole: `1e-8` off square it moves a wall of 2000 by 2e-5.
        let read = |x: &Expansion| x.enclosure().mid();
        let (axb, t) = triple([(a.axes.o, za), (b.axes.o, zb)]);
        let [wx, wy, wz] = [&axb[0], &axb[1], &axb[2]].map(read);
        let w = Vec3::new(wx, wy, wz);
        let len = w.length();
        if len.is_nan() || len <= 0.0 {
            return None;
        }
        let d = read(&t).abs() / len;
        if (r[1] - r[0]) + d > 2.0 * tol {
            return None;
        }
        let zb_e = [zb.x, zb.y, zb.z].map(Expansion::of);
        let dot_ab = dot_e(&[za.x, za.y, za.z].map(Expansion::of), &zb_e);
        let along = read(&dot_ab).abs();
        // `|z_a| |z_b|`: the frames' axes are units to a rounding only.
        let whole = (len * len + along * along).sqrt();
        let (s, c) = (len / whole, along / whole);
        let turn = f64::from(t.sign());
        let n = w / if turn < 0.0 { -len } else { len };
        let y = za.cross(n);
        let y = y / y.length();
        // `y' = c y + s z` is square to `b`'s axis, turned along `a`'s, where that leans against `y`.
        // `y . z_b` has the sign of `-t`: `z_a x (z_a x z_b) . z_b = (z_a . z_b)^2 - z_a^2 z_b^2`.
        let leans = (turn < 0.0) == (dot_ab.sign() >= 0);
        let z = za / if leans { -za.length() } else { za.length() };
        // The foot on `a`'s axis, `(o_b - o_a) . (z_b x w) / w^2` along it.
        let between = [
            Expansion::difference(b.axes.o.x, a.axes.o.x),
            Expansion::difference(b.axes.o.y, a.axes.o.y),
            Expansion::difference(b.axes.o.z, a.axes.o.z),
        ];
        let foot = dot_e(&between, &cross_e(&zb_e, &axb)).quotient(&dot_e(&axb, &axb));
        let o = a.axes.o + za * foot;
        // Heights: `a`'s extent, and `b`'s, whose point at the height `h` on its axis stands
        // within `r_b s` of `c h` off the foot.
        let ends = |x: &Revolution, slack: f64| {
            let [h0, h1] = x.heights.map(|h| (x.axes.o + x.axes.z * h - o).dot(z));
            [h0.min(h1) - slack, h0.max(h1) + slack]
        };
        let far = |[h0, h1]: [f64; 2]| h0.abs().max(h1.abs());
        let [a0, a1] = ends(a, 0.0);
        let [b0, b1] = ends(b, r[1] * s);
        let window = [a0.max(b0), a1.min(b1)];
        let places = [o, a.axes.o, b.axes.o].map(|p| p.to_vec().length());
        let size = places.iter().sum::<f64>() + a.reach + b.reach + far(window);
        Some(Self {
            o,
            axes: [n, y, z],
            r,
            d,
            s,
            c,
            versed: s * s / (1.0 + c),
            window,
            rounding: ROUND * size,
            tilt: ROUND * ((b.axes.o - a.axes.o).length() + a.reach + b.reach) / s,
            placed: places_rounded(o, r[1]),
        })
    }

    /// `G(x)` (module docs).
    fn gap(&self, x: f64) -> f64 {
        let [ra, rb] = self.r;
        (rb - ra) * (rb + ra) + self.d * (2.0 * x - self.d)
    }

    /// At least how far apart the branches pass each other on the walls' halves about `x = r_a`
    /// and about `x = -r_a`: a proof that they part, never that they meet ([`Self::node`]).
    ///
    /// Let `g` be `|G|` where the section comes nearest the neck: `x = r_a`; `x = -r_a`, or
    /// `d - r_b` where `b`'s wall stands inside there. `G` falls off from it by at most `k y^2`,
    /// `k = 2 d / r_a` (`y'` for `y` on `b`), as `r - |x| <= y^2 / r` on a half. So
    /// `(s + k) p^2 >= g + (s - k) q^2` with the `p`, `q` of the module docs, and where `k <= s`
    /// the branches stand on either side of `|p| < sqrt(g / (s + k))`. For any `k <= 1`,
    /// `y'^2 >= g`, and they differ in its sign.
    fn necks(&self) -> [f64; 2] {
        let [ra, rb] = self.r;
        let k = 2.0 * self.d / ra;
        let over = if k <= self.s { self.s + k } else { 1.0 };
        let low = self.gap(-ra);
        let low = if low < 0.0 {
            self.gap(self.d - rb).min(0.0)
        } else {
            low
        };
        [self.gap(ra), low].map(|g| {
            if k <= 1.0 {
                2.0 * (g.abs() / over).sqrt()
            } else {
                0.0
            }
        })
    }

    /// How far the bisecting planes' ellipses ([`super::quadric`]) may stand from the section, and
    /// the section from them, where that is within the tolerance and the branches are not proved
    /// farther apart than it ([`Self::necks`]): the pair is then read as crossing in two nodes.
    ///
    /// The ellipses are `y' = +-y` on either wall. `y'^2 - y^2 = s (p^2 - q^2)` with `p`, `q`
    /// square coordinates of the plane of `y` and `z`: its eigenvalues have the sum
    /// `c^2 + s^2 - 1 = 0` and the product `-s^2`. Let `m >= |G|` over both walls and
    /// `h = sqrt(m / s)`. From a point of an ellipse, `|p| = |q|`, moving outward by at most `h` the
    /// one of them that `G`'s sign asks for takes `s (p^2 - q^2)` past `+-m`, so past `G` wherever
    /// the wall takes `x`; from a point of the section, inward by at most `h` makes them equal.
    /// Followed on the wall the way is longer by one over the cosine of the wall's angle from the
    /// neck: at most 1.0002 where `|y| <= 2 r_a / 128`, which holds from `|y| <= r_a / 128` where
    /// `h <= r_a / 128`. Past that, along the ruling, `z` moves by
    /// `|sqrt(y^2 +- G) - |y|| / s <= m / (s |y|) = h^2 / |y| <= h`.
    ///
    /// Zero, and nothing stated, for equal radii on axes that meet, whose section the ellipses are.
    /// Radii that differ by a rounding are not that: `1e-12` apart at a sine of `4.5e-4` the
    /// branches pass 2.3e-4 apart, wherever the pair stands.
    pub(super) fn node(&self, tol: f64) -> Option<f64> {
        let [ra, rb] = self.r;
        let [n0, n1] = self.necks();
        let m = (rb - ra) * (rb + ra) + self.d * (2.0 * rb + 3.0 * self.d);
        let h = (m / self.s).sqrt();
        // The planes are read from the axes' sum and difference, whose rounding tilts them.
        let near = 1.0005 * h + self.tilt + self.rounding;
        if n0.max(n1) > tol || h > ra / 128.0 || near.is_nan() || near > tol {
            return None;
        }
        Some(if m > 0.0 { near } else { 0.0 })
    }

    /// Whether the walls are one radius on axes that meet as far as their stored places can say:
    /// the axes stand apart by no more than the coordinates' rounding, and the branches that
    /// opens stay near the ellipses beside the radius ([`Self::node`]'s `h`). Bars of 5 turned in
    /// space `1e5` out stand `1e-11` apart as stored, which parts the branches by `3e-5`: the
    /// numbers do not say whether they meet, or which way they pass (`super::nodal`, "Placed far
    /// out"). Radii are stored as they are given, so theirs must agree to a rounding of their own.
    ///
    /// A ruling `y` from the node crosses the section up to `h^2 / y` from where it crosses the
    /// ellipse ([`Self::node`]). A wall's own end in its angle, its seam, is such a ruling, and is
    /// cut with the other wall, not with the ellipse: the two places may not be more than the
    /// tolerance apart, unless the seam is on the node.
    ///
    /// On the node means where the seam crosses the ellipses, not how near its ruling passes. On
    /// either wall the ruling at `y` meets them at `(+-1 - c) y / s` along it, so the farther
    /// crossing is `|y| (1 + c) / s` from the node: at a sine of 0.001 a seam 8e-6 beside the
    /// node crosses 0.016 mm along. That, with the chord across the wall and the roundings, is
    /// within the tolerance, or the seam is beside the node.
    ///
    /// The branches themselves cross such a seam elsewhere: `y'^2 = y^2 + G`, `|G| <= m`
    /// ([`Self::node`]), so at most `(sqrt(y^2 + m) + c |y|) / s` along it from the node. That is one
    /// distance, the seam's own offset in it, and with the way across and the roundings it must be within
    /// `capture`, the caller's: past it the pair is not taken either. The two are not bounded apart, as they
    /// add up: with the branches 0.009998 off along a seam 1.9e-7 beside the node, the farther crossing is
    /// 0.0100027 from it.
    ///
    /// Owed: the mesher does not refine a body cut at the nodes of bars that lean by less than about
    /// 0.7 degrees, exact ones at the origin among them. Until it does, a lean under a sine of
    /// [`SHALLOW`] leaves the pair to the two branches, whose body it meshes.
    ///
    /// A seam farther off than the node takes in crosses each ellipse by itself, however near the node: a
    /// Boolean reads it against the same answer ([`super::necks`]) and cuts it there (row PF10092).
    pub(super) fn stored(&self, walls: [&Revolution; 2], tol: f64, capture: f64) -> bool {
        if !self.a_rounding_apart() {
            return false;
        }
        let [ra, rb] = self.r;
        let m = (rb - ra) * (rb + ra) + self.d * (2.0 * rb + 3.0 * self.d);
        let h2 = m / self.s;
        // The node on one wall and on the other, and the roundings.
        let slack = self.tilt + self.rounding + self.d + (rb - ra);
        walls.iter().all(|w| {
            let Form::Cylinder { r } = w.form else {
                return false;
            };
            let across = self.axes[0].cross(w.axes.z);
            w.around.iter().all(|&u| {
                let out = w.axes.x * fmath::cos(u) + w.axes.y * fmath::sin(u);
                let y = r * out.dot(across).abs();
                let sagitta = y * y / (r + r * out.dot(self.axes[0]).abs());
                // How far from the node the seam is at `along` the wall.
                let off = |along: f64| (along * along + y * y + sagitta * sagitta).sqrt() + slack;
                let ellipse = off(y * (1.0 + self.c) / self.s);
                let branch = off(((y * y + m).sqrt() + self.c * y) / self.s);
                (ellipse <= tol && branch <= capture) || (ellipse > tol && h2 / y + slack <= tol)
            })
        })
    }

    /// Whether [`Self::stored`] has to look at the seams at all, and so at the caller's capture
    /// distance: one radius, axes a rounding apart that lean enough, and a small opening.
    pub(super) fn a_rounding_apart(&self) -> bool {
        let [ra, rb] = self.r;
        let m = (rb - ra) * (rb + ra) + self.d * (2.0 * rb + 3.0 * self.d);
        rb - ra <= rounding_of_copies(rb).mm()
            && self.s >= SHALLOW
            && self.d <= self.placed
            && (m / self.s).sqrt() <= ra / 128.0
    }

    /// Whether the section crosses the ruling of a wall through `at` on both sides of the neck
    /// beside `at`, by more than the tolerance; `first` says the wall is `a`. A ruling runs on over
    /// the neck within twice the tolerance of the other wall, which an intersector reads as one
    /// touch. `at` is a point of it by the neck.
    ///
    /// `y'^2 = y^2 + G`, `y` the ruling's own offset on `a`, `y'` on `b`. Where `G > 0` a ruling of `a`
    /// has a root on either branch, and so has one of `b` where `G < 0`: the branches part there by
    /// [`Self::necks`]. The other way round a ruling meets one branch twice or not at all: it stands
    /// past the branch's nearest place, `sqrt |G|` out, by the difference of the two.
    pub(super) fn ruling_crossed(&self, at: Point3, first: bool, tol: f64) -> bool {
        let from = at - self.o;
        let [n, y, z] = self.axes;
        let up = from.dot(n);
        let g = self.gap(up);
        let [high, low] = self.necks();
        if (g > 0.0) == first {
            return (if up >= 0.0 { high } else { low }) > tol;
        }
        let along = from.dot(y);
        let own = if first {
            along
        } else {
            self.c * along + self.s * from.dot(z)
        };
        own.abs() - g.abs().sqrt() > tol + self.rounding
    }

    /// Whether the branches cross, within the tolerance, at one neck and pass each other at the
    /// other: one rod inside the other and touching it, `d = r_b - r_a`.
    pub(super) fn touches(&self, tol: f64) -> bool {
        let [n0, n1] = self.necks();
        (n0 <= tol) != (n1 <= tol)
    }

    /// `y'`, `y` and `x` to the point of the section with its tangent. The tangent is
    /// `grad F_a x grad D` over 4, `(x, y, 0) x (-d, c y' - y, s y')`.
    fn place(&self, x: f64, y: f64, yb: f64, back: bool) -> Option<Place> {
        let across = if y * yb > 0.0 {
            self.gap(x) / (yb + y) + self.versed * y
        } else {
            yb - self.c * y
        };
        let z = across / self.s;
        // `c y' - y = (y' - c y) c - s^2 y`.
        let g = across * self.c - self.s * self.s * y;
        let t = [y * yb * self.s, -x * yb * self.s, x * g + self.d * y];
        let l = norm(t);
        if !(l > 0.0 && l.is_finite() && z.is_finite()) {
            return None;
        }
        let k = if back { -1.0 / l } else { 1.0 / l };
        Some(Place {
            p: [x, y, z],
            d: t.map(|v| v * k),
        })
    }

    /// The section's point at `t` of `on`.
    fn at(&self, on: &Stretch, t: f64) -> Option<Place> {
        let [ra, rb] = self.r;
        let (sin, cos) = fmath::sin_cos(t);
        let onward = on.t[1] > on.t[0];
        // The tangent's part round the axis is `-s y'` times the angle's own way on `a`, `-s y`
        // times it on `b`.
        let back = (on.sign > 0.0) == onward;
        if on.on_a {
            let (x, y) = (ra * cos, ra * sin);
            let yb = on.sign * (y * y + self.gap(x)).max(0.0).sqrt();
            self.place(x, y, yb, back)
        } else {
            let (x, yb) = (self.d + rb * cos, rb * sin);
            let y = on.sign * (yb * yb - self.gap(x)).max(0.0).sqrt();
            self.place(x, y, yb, back)
        }
    }

    /// The section's stretches in the order they join, a loop each.
    fn loops(&self) -> Vec<Vec<Stretch>> {
        use core::f64::consts::{PI, TAU};
        let [ra, rb] = self.r;
        if self.gap(-ra) >= 0.0 {
            return [1.0, -1.0]
                .map(|sign| {
                    // From half-way between the necks, where no curve turns tightly.
                    let t = [0.5 * PI, PI, 1.5 * PI, TAU, 2.5 * PI];
                    t.windows(2)
                        .filter_map(|w| match *w {
                            [t0, t1] => Some(Stretch {
                                on_a: true,
                                sign,
                                t: [t0, t1],
                            }),
                            _ => None,
                        })
                        .collect()
                })
                .into();
        }
        // `G(x_0) = 0`.
        let x0 = 0.5 * (self.d - (rb - ra) * (rb + ra) / self.d);
        let ta = fmath::acos((x0 / ra).clamp(-1.0, 1.0));
        let tb = fmath::acos(((x0 - self.d) / rb).clamp(-1.0, 1.0));
        let mut out = Vec::with_capacity(8);
        for sign in [1.0, -1.0] {
            for (on_a, t) in [
                (true, [-ta * sign, 0.0]),
                (true, [0.0, ta * sign]),
                (false, [if sign > 0.0 { tb } else { TAU - tb }, PI]),
                (false, [PI, if sign > 0.0 { TAU - tb } else { tb }]),
            ] {
                out.push(Stretch { on_a, sign, t });
            }
        }
        vec![out]
    }

    /// Whether every height of `on` between `t0` and `t1` lies outside the window: `sin` and
    /// `cos` move by at most the angle's change, and the roots grow with their squares.
    fn outside(&self, on: &Stretch, t0: f64, t1: f64) -> bool {
        let [ra, rb] = self.r;
        let (sin, cos) = fmath::sin_cos(0.5 * (t0 + t1));
        let half = 0.5 * (t1 - t0).abs() * (1.0 + 4.0 * f64::EPSILON) + 4.0 * f64::EPSILON;
        let (r, off) = if on.on_a { (ra, 0.0) } else { (rb, self.d) };
        let own = [r * (sin - half), r * (sin + half)];
        let g = [
            self.gap(off + r * (cos - half)),
            self.gap(off + r * (cos + half)),
        ];
        let least = if own[0] > 0.0 {
            own[0]
        } else if own[1] < 0.0 {
            -own[1]
        } else {
            0.0
        };
        let most = own[0].abs().max(own[1].abs());
        let (low, high) = if on.on_a {
            (least * least + g[0], most * most + g[1])
        } else {
            (least * least - g[1], most * most - g[0])
        };
        // The squares' own rounding, which a root near zero would take to its half power.
        let blur = ROUND * (most * most + g[0].abs().max(g[1].abs()));
        let (low, high) = ((low - blur).max(0.0).sqrt(), (high + blur).max(0.0).sqrt());
        let root = if on.sign > 0.0 {
            [low, high]
        } else {
            [-high, -low]
        };
        let (y, yb) = if on.on_a { (own, root) } else { (root, own) };
        let (z0, z1) = (
            (yb[0] - self.c * y[1]) / self.s,
            (yb[1] - self.c * y[0]) / self.s,
        );
        let slack = ROUND * (ra + rb + self.d) / self.s + self.rounding;
        let [w0, w1] = self.window;
        z0 - slack > w1 || z1 + slack < w0
    }

    /// The proof of the module docs for one cubic in the pair's axes: how far it may stand
    /// from the section of the two walls as given, its place in space and the roundings of the
    /// pair's own sizes included.
    fn proved(&self, q: &[[f64; 3]; 4]) -> Option<f64> {
        let [ra, rb] = self.r;
        let [x, y, z] = [0, 1, 2].map(|k: usize| q.map(|p| p.get(k).copied().unwrap_or(f64::NAN)));
        let apart: Vec<f64> = z
            .iter()
            .zip(&y)
            .map(|(z, y)| self.s * z - self.versed * y)
            .collect();
        let sum: Vec<f64> = apart.iter().zip(&y).map(|(a, y)| a + 2.0 * y).collect();
        let largest = |v: &[f64]| v.iter().fold(0.0, |m: f64, x| m.max(x.abs()));
        let (xx, yy) = (times(&x, &x), times(&y, &y));
        let off = xx
            .iter()
            .zip(&yy)
            .map(|(p, q)| (p + q - ra * ra).abs())
            .fold(0.0, f64::max)
            + 32.0 * f64::EPSILON * ra * ra;
        let e = off / ra;
        // `D`, `G` taken into the sextics' coefficients (degree 0 and `x` raised by a constant).
        let gx = times(&x, &[1.0, 1.0, 1.0, 1.0]);
        let part = times(&apart, &sum);
        // `y' - y` is a difference: its rounding is its terms', not its own (square to each other the
        // terms are the radius, however near `y` and `y'` are).
        let terms = self.s * largest(&z) + self.versed * largest(&y);
        let round = ROUND
            * (terms * (terms + 2.0 * largest(&y))
                + (rb - ra) * (rb + ra)
                + self.d * (2.0 * largest(&x) + self.d));
        let level = part
            .iter()
            .zip(&gx)
            .map(|(p, x)| (p - self.gap(*x)).abs())
            .fold(0.0, f64::max)
            + round;
        // Half the gradient of `D` at each control point: linear in the point.
        let slope: Vec<[f64; 3]> = apart
            .iter()
            .zip(&y)
            .map(|(a, y)| {
                let yb = a + y;
                [-self.d, a - self.versed * yb, self.s * yb]
            })
            .collect();
        // The slope's own rounding.
        let blur = ROUND * (self.d + terms + self.s * (terms + largest(&y)));
        let near = Level {
            off: e,
            most: level,
            slope: &slope,
            blur,
            bend: self.s,
            r: ra,
        }
        .reach(q, [0.0; 2])?;
        // A cubic may run past the window: its own far point's place in space.
        let placed = self.rounding + ROUND * q.iter().map(|p| norm(*p)).fold(0.0, f64::max);
        Some(near + placed)
    }

    /// The point `l` of the pair's axes in space.
    fn space(&self, [x, y, z]: [f64; 3]) -> [f64; 3] {
        let [ex, ey, ez] = self.axes;
        let p = self.o + ex * x + ey * y + ez * z;
        [p.x, p.y, p.z]
    }

    /// The cubics of `on` from `from` to `to`, halved until each is proved within `goal`, onto
    /// `runs` (a dropped part ends the run).
    fn fit(
        &self,
        on: &Stretch,
        (t0, from): (f64, Place),
        (t1, to): (f64, Place),
        goal: f64,
        depth: u32,
        runs: &mut Vec<Option<Cubic>>,
    ) -> Option<()> {
        if runs.len() >= MOST {
            return None;
        }
        if self.outside(on, t0, t1) {
            runs.push(None);
            return Some(());
        }
        if let Some((q, length)) = hermite(&from, &to)
            && let Some(off) = self.proved(&q)
            && off <= goal
            && self.follows(&from, &to, length, goal)
        {
            runs.push(Some(Cubic {
                p: q.iter().map(|p| self.space(*p)).collect(),
                ends: [from, to],
                length,
            }));
            return Some(());
        }
        if depth >= DEPTH {
            return None;
        }
        let tm = 0.5 * (t0 + t1);
        let mid = (tm, self.at(on, tm)?);
        self.fit(on, (t0, from), mid, goal, depth + 1, runs)?;
        self.fit(on, mid, (t1, to), goal, depth + 1, runs)
    }

    /// [`follows`], for a curve of this pair.
    fn follows(&self, from: &Place, to: &Place, length: f64, goal: f64) -> bool {
        let [ra, rb] = self.r;
        let [w0, w1] = self.window;
        // No curve is taller than its loop, `|z| <= (|y'| + |y|) / s`.
        let tall = (w1 - w0).min(2.0 * (ra + rb) / self.s);
        follows(from, to, length, tall + 4.0 * ra, goal)
    }

    /// One loop's cubics as runs, each proved within `goal`.
    fn trace(&self, stretches: &[Stretch], goal: f64) -> Option<Vec<Run>> {
        let mut parts = Vec::new();
        let first = stretches.first()?;
        let start = self.at(first, first.t[0])?;
        let mut from = start;
        for (i, on) in stretches.iter().enumerate() {
            // Two stretches meet at one point, given by the first; the last at the start.
            let to = if i + 1 == stretches.len() {
                start
            } else {
                self.at(on, on.t[1])?
            };
            self.fit(on, (on.t[0], from), (on.t[1], to), goal, 0, &mut parts)?;
            from = to;
        }
        Some(runs(parts))
    }
}

/// What a cubic beside a cylinder and a second quadric is proved from (module docs, "Fitted and
/// proved"): `D`, zero on the second wall, a quadratic form whose second derivative is at most
/// `2 bend`.
pub(super) struct Level<'a> {
    /// How far the cubic stands from the cylinder.
    pub(super) off: f64,
    /// The most of `|D|` along the cubic.
    pub(super) most: f64,
    /// Half the gradient of `D` at the cubic's control points.
    pub(super) slope: &'a [[f64; 3]],
    /// The rounding of a part of the gradient.
    pub(super) blur: f64,
    pub(super) bend: f64,
    /// The cylinder's radius, its axis along the third coordinate.
    pub(super) r: f64,
}

impl Level<'_> {
    /// How far the cubic `q` may stand from where `D` is zero on the cylinder, whose axis stands
    /// at `centre` in the axes of `q`.
    pub(super) fn reach(&self, q: &[[f64; 3]; 4], centre: [f64; 2]) -> Option<f64> {
        let (e, r) = (self.off, self.r);
        let [cx, cy] = centre;
        let g = 2.0 * self.slope.iter().map(|v| norm(*v)).fold(0.0, f64::max);
        // Square to the cubic on the cylinder at its middle.
        let [q0, q1, q2, q3] = *q;
        let along = sub(add(q3, q2), add(q1, q0));
        let mid = scale(add(add(q0, q3), scale(add(q1, q2), 3.0)), 0.125);
        let m = cross([mid[0] - cx, mid[1] - cy, 0.0], along);
        let l = norm(m);
        if l.is_nan() || l <= 0.0 {
            return None;
        }
        let m = scale(m, 1.0 / l);
        let toward = |v: &[f64; 3]| 2.0 * dot(m, *v);
        let way = toward(self.slope.first()?).signum();
        let rate = self
            .slope
            .iter()
            .map(|v| way * toward(v))
            .fold(f64::INFINITY, f64::min);
        let lean = q
            .iter()
            .map(|p| (m[0] * (p[0] - cx) + m[1] * (p[1] - cy)).abs())
            .fold(0.0, f64::max)
            / r
            + 2.0 * e / r;
        let k = rate - g * lean - 2.0 * self.bend * e - self.blur;
        let start = self.most + g * e + self.bend * e * e;
        let reach = 2.0 * start / k;
        // The gradient over the run, `2 bend` its greatest rate of change.
        let bend = 2.0 * self.bend + (g + 2.0 * self.bend * (e + reach)) / r;
        (k > 0.0 && 2.0 * bend * reach <= k).then_some(e + reach)
    }
}

/// Whether a cubic from `from` to `to` turns as the section does: no more than [`TURN`], and,
/// where the section turns tighter
/// than the shape check's least radius (a ten-thousandth of the curve's box, with twice
/// the room): the check passes such a knee over where the curve's curvature is within `8 a k^2`
/// of the surfaces' `k`, `a` the distance stated. A cubic's end on an arc of the angle `w`
/// reads `k (1 + 0.57 w^2)`, so within that where `length w <= 7 a`.
///
/// `size` is no less than the curve's box.
pub(super) fn follows(from: &Place, to: &Place, length: f64, size: f64, goal: f64) -> bool {
    let turn = norm(sub(to.d, from.d));
    turn <= TURN && (length >= 2e-4 * size * turn || length * turn <= 7.0 * goal)
}

/// The parts of a loop as runs: a run broken by nothing is closed, else the loop is read
/// from a break.
fn runs(mut parts: Vec<Option<Cubic>>) -> Vec<Run> {
    let Some(at) = parts.iter().position(Option::is_none) else {
        return vec![Run {
            cubics: parts.into_iter().flatten().collect(),
            closed: true,
        }];
    };
    parts.rotate_left(at);
    let mut out: Vec<Run> = Vec::new();
    let mut open = false;
    for part in parts {
        let Some(c) = part else {
            open = false;
            continue;
        };
        match out.last_mut() {
            Some(run) if open => run.cubics.push(c),
            _ => out.push(Run {
                cubics: vec![c],
                closed: false,
            }),
        }
        open = true;
    }
    out
}

/// The cubic with unit speed at its ends and its middle on its own length, with that length:
/// `(16 - |d_0 + d_1|^2) l^2 + 12 (p_1 - p_0) . (d_0 + d_1) l - 36 |p_1 - p_0|^2 = 0`.
pub(super) fn hermite(from: &Place, to: &Place) -> Option<([[f64; 3]; 4], f64)> {
    let chord = sub(to.p, from.p);
    let sum = add(from.d, to.d);
    let (a, b, c) = (
        16.0 - dot(sum, sum),
        6.0 * dot(chord, sum),
        36.0 * dot(chord, chord),
    );
    let l = c / (b + (b * b + a * c).sqrt());
    if !(l > 0.0 && l.is_finite()) {
        return None;
    }
    let third = l / 3.0;
    Some((
        [
            from.p,
            add(from.p, scale(from.d, third)),
            sub(to.p, scale(to.d, third)),
            to.p,
        ],
        l,
    ))
}

/// The section of the pair inside both extents, oriented along `n_a x n_b`; `None` for the
/// general way: branches passing within the tolerance of each other, walls overlapping by no
/// more than it, a curve grazing a side of an extent, or a cubic that cannot be proved.
///
/// perf: replaces the general method's trace of such pairs, and the ellipses of nearer ones.
pub(super) fn section(pair: &Pair, clip: &Clip<'_>, tol: f64) -> Option<Closed<Intersection>> {
    let [ra, rb] = pair.r;
    if pair.d - (ra + rb) > tol + pair.rounding {
        return Some(Closed::Solved(Intersection::Empty));
    }
    let [n0, n1] = pair.necks();
    let neck = n0.min(n1);
    if !(neck > tol && ra + rb - pair.d > 2.0 * tol) {
        return None;
    }
    let goal = SHARE * tol.min(neck);
    let sides = clip.sides();
    let mut curves = Vec::new();
    for stretches in pair.loops() {
        let runs = pair.trace(&stretches, FIRST * goal)?;
        for run in runs {
            // The lone places are left out, as the pieces no longer than the tolerance are below.
            let (parts, _) = clipped(&run, clip, &sides, tol)?;
            for mut kept in parts {
                // The joined cubic is a [`STUB`] longer than one that was proved within [`FIRST`]
                // of the goal.
                kept.joined(goal, |q| pair.proved(q), |p| pair.space(p))?;
                // A piece no longer than the tolerance is a place on the extents' sides.
                let length = kept.length();
                if length > tol {
                    curves.push(written(&kept, clip, goal, 0.5 * length)?);
                }
            }
        }
    }
    Some(Closed::Solved(Intersection::pieces(curves, Vec::new())))
}

/// The part of a cubic inside both extents, from `t[0]` to `t[1]`, with the places it crosses
/// their sides.
struct Inside {
    cubic: usize,
    t: [f64; 2],
    cuts: Vec<f64>,
}

/// The parts of `run` inside both extents, each cubic cut where it crosses a side; `None`
/// where a crossing is not isolated.
///
/// The extents hold a point `tol` past a side, so a cubic whose joint lies that near past one
/// is held to the joint, though the next cubic is not: such an end is taken back to the side.
///
/// With the places on the run that both extents hold and no part of it beside them: where a side
/// of the one meets a side of the other on it.
pub(super) fn clipped(
    run: &Run,
    clip: &Clip<'_>,
    sides: &[(Vec3, f64)],
    tol: f64,
) -> Option<(Vec<Run>, Vec<Point3>)> {
    let mut parts: Vec<Option<Inside>> = Vec::new();
    // Each place the run is cut at or joined, with whether it goes on inside from there.
    let mut places: Vec<(&Cubic, f64, bool)> = Vec::new();
    for (i, cubic) in run.cubics.iter().enumerate() {
        let mut cuts = vec![0.0, 1.0];
        for (n, k) in sides {
            let f: Vec<f64> = cubic
                .p
                .iter()
                .map(|p| n.dot(Vec3::from_array(*p)) + k)
                .collect();
            if f.iter().all(|x| *x > 0.0) || f.iter().all(|x| *x < 0.0) {
                continue;
            }
            let roots = bernstein_roots(&f, 0.0, 1.0, RootLimits::DEFAULT);
            if !roots.isolated {
                return None;
            }
            cuts.extend(roots.places);
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        // Cut only where the curve enters or leaves: two rods' ends cross it within a hair of
        // each other (both square to the plane through the axes' normal), and a cut at each left
        // a cubic of `1e-7` whose control points are one to the shape check.
        let mut kept: Vec<([f64; 2], bool)> = Vec::new();
        for w in cuts.windows(2) {
            let &[t0, t1] = w else { continue };
            let (head, _) = split(&cubic.p, 0.5 * (t0 + t1)).ok()?;
            let inside = clip.contains(Point3::from_array(*head.last()?));
            places.push((cubic, t0, inside));
            match kept.last_mut() {
                Some((span, was)) if *was == inside => span[1] = t1,
                _ => kept.push(([t0, t1], inside)),
            }
        }
        for (t, inside) in kept {
            parts.push(inside.then(|| Inside {
                cubic: i,
                t,
                cuts: cuts.clone(),
            }));
        }
    }
    if !run.closed {
        // An open run's ends are breaks.
        parts.push(None);
        places.push((run.cubics.last()?, 1.0, false));
    }
    let mut lone: Vec<Point3> = Vec::new();
    let mut before = places.last().is_some_and(|(_, _, inside)| *inside);
    for &(cubic, t, inside) in &places {
        if !before && !inside {
            let p = cubic.point(t)?;
            // Two sides cross the run at one place up to roundings.
            if clip.contains(p) && !lone.iter().any(|q| q.distance(p) <= tol) {
                lone.push(p);
            }
        }
        before = inside;
    }
    let n = parts.len();
    let breaks: Vec<bool> = parts.iter().map(Option::is_none).collect();
    let broken = |i: usize| breaks.get(i % n).copied().unwrap_or(false);
    for (i, part) in parts.iter_mut().enumerate() {
        let Some(part) = part else { continue };
        let length = run.cubics.get(part.cubic)?.length;
        let [t0, t1] = part.t;
        let near = |a: f64, b: f64| (b - a) * length <= 2.0 * tol;
        if t1 == 1.0
            && broken(i + 1)
            && let Some(&t) = part.cuts.iter().rev().find(|t| **t < 1.0)
            && t > t0
            && near(t, t1)
        {
            part.t[1] = t;
        }
        if t0 == 0.0
            && broken(i + n - 1)
            && let Some(&t) = part.cuts.iter().find(|t| **t > 0.0)
            && t < part.t[1]
            && near(t0, t)
        {
            part.t[0] = t;
        }
    }
    let parts = parts
        .into_iter()
        .map(|part| match part {
            None => Some(None),
            Some(p) => run.cubics.get(p.cubic)?.between(p.t).map(Some),
        })
        .collect::<Option<Vec<_>>>()?;
    Some((runs(parts), lone))
}

/// The run as one C1 cubic spline on its length, turned to run along `n_a x n_b` as it does at
/// the length `at`.
pub(super) fn written(run: &Run, clip: &Clip<'_>, near: f64, at: f64) -> Option<IntersectionCurve> {
    let mut knots = vec![0.0; 4];
    let mut points: Vec<[f64; 3]> = Vec::new();
    let mut t = 0.0;
    let last = run.cubics.len().checked_sub(1)?;
    for (i, c) in run.cubics.iter().enumerate() {
        let [p0, p1, p2, p3] = *c.p.as_slice() else {
            return None;
        };
        if i == 0 {
            points.push(p0);
        }
        points.extend([p1, p2]);
        t += c.length;
        // The joint lies on the line of its neighbours, in the ratio of the lengths.
        if i == last {
            points.push(if run.closed { *points.first()? } else { p3 });
            knots.extend([t; 4]);
        } else {
            knots.extend([t; 2]);
        }
    }
    let curve = NurbsCurve::new(KnotVector::new(3, knots).ok()?, points, None).ok()?;
    let from = if at < t {
        Approach::Above
    } else {
        Approach::Below
    };
    let [p, d] = curve.derivs::<2>(at.min(t), from).ok()?;
    let curve = if clip.backwards(Point3::from_array(p), Vec3::from_array(d)) {
        curve.reversed()
    } else {
        curve
    };
    let domain = curve.domain();
    Some(IntersectionCurve {
        near: Length::from_mm(near),
        ..IntersectionCurve::new(
            Curve::Nurbs(Arc::new(curve)),
            Extent1d::new(domain.min(), domain.max())?,
            Transversal,
        )
    })
}

/// The point of the cubic `q` at `t`, with its unit tangent.
fn place_on(q: &[[f64; 3]; 4], t: f64) -> Option<Place> {
    let mix = |v: &[[f64; 3]]| -> Vec<[f64; 3]> {
        v.windows(2)
            .filter_map(|w| Some(add(scale(*w.first()?, 1.0 - t), scale(*w.last()?, t))))
            .collect()
    };
    let two = mix(&mix(q));
    let p = *mix(&two).first()?;
    let d = sub(*two.last()?, *two.first()?);
    let l = norm(d);
    (l > 0.0 && l.is_finite()).then(|| Place {
        p,
        d: scale(d, 1.0 / l),
    })
}

/// The product of two polynomials in Bernstein form.
pub(super) fn times(a: &[f64], b: &[f64]) -> Vec<f64> {
    let (p, q) = (a.len().saturating_sub(1), b.len().saturating_sub(1));
    (0..=p + q)
        .map(|k| {
            let total: f64 = a
                .iter()
                .enumerate()
                .filter_map(|(i, x)| {
                    let j = k.checked_sub(i)?;
                    Some(x * b.get(j)? * binomial(p, i) * binomial(q, j))
                })
                .sum();
            total / binomial(p + q, k)
        })
        .collect()
}

fn dot([a, b, c]: [f64; 3], [x, y, z]: [f64; 3]) -> f64 {
    a * x + b * y + c * z
}

pub(super) fn norm(v: [f64; 3]) -> f64 {
    dot(v, v).sqrt()
}

fn scale(v: [f64; 3], k: f64) -> [f64; 3] {
    v.map(|x| x * k)
}

fn add([a, b, c]: [f64; 3], [x, y, z]: [f64; 3]) -> [f64; 3] {
    [a + x, b + y, c + z]
}

pub(super) fn sub([a, b, c]: [f64; 3], [x, y, z]: [f64; 3]) -> [f64; 3] {
    [a - x, b - y, c - z]
}

fn cross([a, b, c]: [f64; 3], [x, y, z]: [f64; 3]) -> [f64; 3] {
    [b * z - c * y, c * x - a * z, a * y - b * x]
}

#[cfg(test)]
mod tests;
