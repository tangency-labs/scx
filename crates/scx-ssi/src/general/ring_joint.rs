// Written for solidcorex. Apache-2.0.
//! Two ring tori that share a tube circle (row PF12532): two bends of one rod that start from one
//! circle and run off side by side, the second turned about the rod by any angle, of any two
//! radii. The curves in closed form, split at their tangent nodes. (`tube`, "Touching", is the
//! same contact of a bend and a straight rod.)
//!
//! # The closed form
//!
//! Put the origin at the shared circle's centre, `y` square to its plane, `r` its radius. Both
//! axes lie in that plane. Let `a` be the vector from the origin towards the first ring's axis,
//! square to it, of length `1 / R_a`, and `b` the second's: the bends' curvature vectors. With
//! `S = |p|^2 - r^2` the first ring's equation `(|p - c|^2 + R^2 - r^2)^2 = 4 R^2 (|p - c|^2 - h^2)`
//! (`c = a / |a|^2`, `h` along its axis), over `4 R^2`, comes out as
//!
//! `S (1 - a . p + |a|^2 S / 4) = y^2`,
//!
//! and the second's as the same in `b`. Their difference has `S` as a factor:
//!
//! `S ((b - a) . p - (|b|^2 - |a|^2) S / 4) = 0`.
//!
//! So a common point has `S = 0`, and then `y = 0`: the shared circle, along which the rings touch
//! (both normals are radial in its plane). Or it lies where the first ring is cut by the sphere
//! (for `|a| = |b|` the plane) of the other factor. That is all of the intersection.
//!
//! *On the first ring.* With `x` out from its axis, `z` along it, `u` the angle about it from the
//! origin, `v` the tube's from `x`, and `rho = R + r cos v`: `S = 4 R rho sin^2(u / 2)`. With
//! `g = b - a = |g| (cos phi, sin phi)` in `x, z` the second factor is
//!
//! `sin^2(u / 2) = r cos(v - phi) / (R |g| rho)`:
//!
//! one formula for the sphere and the plane. The curve leaves the circle (`u = 0`) at
//! `v = phi +- pi / 2` and nowhere else: the two nodes, the ends of the tube's diameter square to
//! `b - a`. It leaves them along `y`. For bends in one plane they are the tube's top and bottom.
//!
//! *One loop.* With `lam = r / (R |g|)`, and `v = phi + psi` where `cos psi = sin^2 th`,
//! `sin psi = cos th sqrt(1 + sin^2 th)`:
//!
//! ```text
//! x = r cos v - 2 lam sin^2 th
//! y = 2 sin th sqrt(lam (R + r cos v - lam sin^2 th))
//! z = r sin v
//! ```
//!
//! It is smooth in `th` over a whole turn, through both nodes (`th = 0`, `pi`), as long as the
//! root's argument stays above zero, which is as long as the loop keeps off the ring's far side
//! `u = pi`.
//!
//! *Two loops.* Where it does not (two bends to one side whose radii differ by less than about
//! the tube's) the curve is two loops round the ring, one through each node. With
//! `m = R |g| sin^2(u / 2)`, `e = (cos phi - m, sin phi)`, `e'` a quarter turn on from `e`, and
//! `G = 1 - 2 m cos phi + m^2 (1 - R^2 / r^2)`:
//!
//! `(cos v, sin v) = (e m R / r +- e' sqrt(G)) / |e|^2`,
//!
//! smooth in `u` over a whole turn while `G > 0`. `G` is 1 at `m = 0` and concave, so its sign at
//! the far side, `m = R |g|`, says which of the two forms holds. There it is
//! `(R_a / R_b)^2 (1 - d^2 / r^2)`, `d` the distance of the rings' centres: two loops where the
//! centres stand nearer than the tube's radius. It is enclosed in intervals, and where they hold
//! nought the loops meet there in a third node to the numbers' rounding, and the pair is the general
//! method's.
//!
//! *One answer for both orders.* That sign is the same whichever ring is first, its enclosure is
//! not. So the pair is read and walked from one of the two, whichever it was given as: the one of
//! the larger bend, of the thicker tube, and between two of one size the one whose stored axis, then
//! centre, is greater in its numbers. ([`Joint::of`]; the walk's order is turned back by
//! [`Walk::swapped`].) The last two part no more than the numbers' rounding does.
//!
//! # Bounds
//!
//! A chord over `dt` of a curve's parameter leaves it by at most `|p''| dt^2 / 8`; `p''` is
//! enclosed over each span in intervals, from the formulas above ([`Jet`]). This holds through the
//! nodes. The chord's own ends stand off the curve by their rounding ([`Pt::fe`]), which is added:
//!
//! - the place in the form's axes, enclosed at the angle in intervals by the same formulas, with
//!   `phi` and `R |g|` as wide as their rounding ([`Joint::place_of`]); at a node also `r` times
//!   `phi`'s, as it is on the circle where `phi` puts it;
//! - the four sums that put it in the world, `eps / 2` of the sum of their terms' sizes a sum and a
//!   coordinate, and the axes' own rounding, a few units of each coordinate along them
//!   ([`Joint::point`]);
//! - of a pair that is the form's exactly, how far the axes as computed stand turned about the first
//!   ring's from those of the two centres, times the reach from it (`turned`). A pair read as the
//!   form's needs none: its form is that of the computed axes, and `charge` is measured from it.
//!
//! # Numbers that are rounded
//!
//! As in `tube` ("Numbers that are rounded"): the pair is read as sharing its circle where its
//! numbers do not tell that it does not. That is asked where the rings meet, at the circle: how far
//! the two tube circles' centres stand apart there, the radii's difference, and the second axis's
//! lean out of the circle's plane over the tube's radius. A pair further apart than its numbers'
//! rounding is the general method's. What the second ring as stored stands off the one of the form
//! altogether (`charge`) is charged to every point; a crossing is claimed only over the spans that
//! prove one, and beside a node, where the normals' sine falls to nothing, the claim is of both
//! surfaces alone.
//!
//! The circle runs at one `u` of each of the form's two rings. On the first as stored too, but on the
//! second as stored only to `charge`: its axis may lean. So a point of the circle states `charge` in
//! its error, and that is the allowance the extents' sides are read with there
//! ([`Course::still`]).
//!
//! Where the axes are one direction as stored, the centres level with it, the radii equal and the
//! centres' distance the sum or the difference of `R_a` and `R_b`, all in exact arithmetic, the pair
//! is the form's exactly and the whole loop is claimed.

use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, Torus};

use super::Traced;
use super::closed_walk::{Bounds, Course, Pt, RunPt, Seg, Walk, Way, traced, wrap, zip2, zip3};
use super::net::up;
use super::ring_pair::Axes;
use crate::SsiError;

use core::f64::consts::{FRAC_PI_2, PI, TAU};

/// The shared circle, `v` its angle; a node is on it.
const CIRCLE: Way = Way { sigma: 1.0, s: 0.0 };
/// The one loop, walked by `phi + pi / 2 + th` (so its nodes stand at their own `v`).
const LOOP: Way = Way { sigma: 1.0, s: 1.0 };

/// The loop round the ring through the node at `v = phi + sigma pi / 2`, walked by `u`.
fn round(sigma: f64) -> Way {
    Way { sigma, s: -1.0 }
}

/// A value and its first two derivatives along a curve's parameter, enclosed over a span.
#[derive(Clone, Copy)]
struct Jet([Ivl; 3]);

impl Jet {
    fn constant(x: Ivl) -> Self {
        Self([x, Ivl::from(0.0), Ivl::from(0.0)])
    }

    fn plus(self, b: Self) -> Self {
        let ([a0, a1, a2], [b0, b1, b2]) = (self.0, b.0);
        Self([a0 + b0, a1 + b1, a2 + b2])
    }

    fn times(self, b: Self) -> Self {
        let ([a0, a1, a2], [b0, b1, b2]) = (self.0, b.0);
        let two = Ivl::from(2.0);
        Self([
            a0 * b0,
            a1 * b0 + a0 * b1,
            a2 * b0 + two * a1 * b1 + a0 * b2,
        ])
    }

    fn scaled(self, k: Ivl) -> Self {
        Self(self.0.map(|x| x * k))
    }

    /// The root; `None` where the value may reach zero.
    fn root(self) -> Option<Self> {
        let [a, a1, a2] = self.0;
        if !a.is_positive() {
            return None;
        }
        let two = Ivl::from(2.0);
        let q = a.sqrt();
        let q1 = a1 / (two * q);
        Some(Self([q, q1, (a2 - two * q1 * q1) / (two * q)]))
    }

    /// One over it; `None` where the value may reach zero.
    fn inverse(self) -> Option<Self> {
        let [a, a1, a2] = self.0;
        if !a.is_positive() {
            return None;
        }
        let i = Ivl::from(1.0) / a;
        let two = Ivl::from(2.0);
        Some(Self([
            i,
            -(a1 * i * i),
            two * a1 * a1 * i * i * i - a2 * i * i,
        ]))
    }
}

/// `x` give or take `e`.
fn about(x: f64, e: f64) -> Ivl {
    Ivl::new((x - e).next_down(), (x + e).next_up())
}

/// The pair, in the axes at the shared circle's centre (module docs).
struct Joint<'s> {
    /// Whether the first ring here is the second given (module docs, "One answer for both orders").
    swap: bool,
    a: Axes<'s>,
    b: Axes<'s>,
    /// The circle's centre; out from the first ring's axis, square to the circle's plane, and
    /// along the first axis.
    c: Point3,
    ex: Vec3,
    ey: Vec3,
    ez: Vec3,
    /// The first ring's radii.
    big: f64,
    small: f64,
    /// `b - a`'s angle in `ex, ez`, `R |b - a|`, and the rounding of each.
    phi: f64,
    turn: f64,
    e_phi: f64,
    e_turn: f64,
    /// Whether the curve is two loops round the ring (module docs, "Two loops").
    two: bool,
    /// How far the second ring as stored may stand from the form's: 0 only where the pair is
    /// the form's exactly.
    charge: f64,
    /// How far the computed axes' turn about the first ring's moves a point of the curve of a pair
    /// that is the form's exactly (module docs, "Bounds").
    turned: f64,
    /// The most the two unit normals turn a unit of length, together.
    kappa: f64,
    /// The bounds of `|S_uu|`, `|S_uv|`, `|S_vv|` of each ring's uv.
    d2: [[f64; 3]; 2],
    bar: f64,
    nodes: Vec<Pt>,
}

/// Whether the two rings share a tube circle exactly as they are stored (module docs, "Numbers that
/// are rounded"): only pairs on one stored axis direction are told so.
fn exactly(a: &Torus, b: &Torus) -> bool {
    let (za, zb) = (*a.frame().z(), *b.frame().z());
    if !(za == zb || za == -zb) || a.minor().mm() != b.minor().mm() {
        return false;
    }
    let (oa, ob) = (a.frame().origin(), b.frame().origin());
    let o = [
        Expansion::difference(ob.x, oa.x),
        Expansion::difference(ob.y, oa.y),
        Expansion::difference(ob.z, oa.z),
    ];
    let z = [za.x, za.y, za.z].map(Expansion::of);
    let dot = |p: &[Expansion; 3], q: &[Expansion; 3]| {
        p[0].mul(&q[0]).add(&p[1].mul(&q[1])).add(&p[2].mul(&q[2]))
    };
    if dot(&o, &z).sign() != 0 {
        return false;
    }
    let (ra, rb) = (a.major().mm(), b.major().mm());
    let far = dot(&o, &o);
    [rb, -rb].into_iter().any(|rb| {
        let s = Expansion::difference(ra, rb);
        far.sub(&s.mul(&s)).sign() == 0
    })
}

impl<'s> Joint<'s> {
    /// The pair of `a` and `b`, whose places are rounded by `stored` ([`super::tube::stored`]),
    /// where it is this module's; its branches are held to `bar`. The same for both orders, but for
    /// `swap`.
    fn of(a: &'s Surface, b: &'s Surface, stored: f64, bar: f64) -> Option<Self> {
        let (Surface::Torus(ta), Surface::Torus(tb)) = (a, b) else {
            return None;
        };
        let numbers = |t: &Torus| {
            let (z, o) = (Axes::of(t).z, t.frame().origin());
            [t.major().mm(), t.minor().mm(), z.x, z.y, z.z, o.x, o.y, o.z]
        };
        let swap = numbers(ta) < numbers(tb);
        let (ta, tb) = if swap { (tb, ta) } else { (ta, tb) };
        let eps = f64::EPSILON;
        let (big, small) = (ta.major().mm(), ta.minor().mm());
        let (wide, thick) = (tb.major().mm(), tb.minor().mm());
        // ring tori of one tube
        if !(small < big && thick < wide) || (thick - small).abs() > bar {
            return None;
        }
        let (aa, ab) = (Axes::of(ta), Axes::of(tb));
        let (za, zb) = (aa.z, ab.z);
        let o = ab.o - aa.o;
        // Square to the circle's plane, in which both axes and both centres lie: of the products
        // that give it, the one its factors' rounding turns least.
        let w = o / (big + wide);
        let ey = [za.cross(zb), za.cross(w), zb.cross(w)]
            .into_iter()
            .max_by(|p, q| p.length().total_cmp(&q.length()))?;
        let ey = (ey - za * ey.dot(za)).normalized()?.as_vec();
        // The second axis in the form's plane, and how far it leans out of it.
        let lean = zb.dot(ey).abs();
        let zb = (zb - ey * zb.dot(ey)).normalized()?.as_vec();
        // The rings' circles in that plane: the two, one of each, nearest each other.
        let (outa, outb) = (ey.cross(za), ey.cross(zb));
        let sides = [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]];
        let apart = |[p, q]: [f64; 2]| (o + outb * (q * wide) - outa * (p * big)).length();
        let [p, q] = sides
            .into_iter()
            .min_by(|x, y| apart(*x).total_cmp(&apart(*y)))?;
        let pass = apart([p, q]);
        // What the numbers may stand from the pair they were made to be: the places' rounding,
        // four units of each centre's reach from the circle (a unit vector's, its product's and
        // its sum's), and eight for the few operations here.
        let few = 12.0 * eps * (big + wide + small.max(thick) + o.length());
        let rounding = up(stored + few);
        let exact = exactly(ta, tb);
        let thicker = (thick - small).abs();
        if !exact && up(pass + thicker + lean * small) > rounding {
            return None;
        }
        let charge = if exact {
            0.0
        } else {
            up(pass + thicker + lean * (wide + small) + rounding)
        };
        if charge > 0.25 * bar {
            return None;
        }
        let ex = outa * p;
        // `ey` along `u`'s way: `ez = ex x ey` is the first axis or its opposite
        let ez = ex.cross(ey);
        // `R (b - a)` in `ex, ez`; `a = -ex / R`, `b = -q outb / wide`.
        let share = big / wide;
        let g = [1.0 - q * outb.dot(ex) * share, -(q * outb.dot(ez) * share)];
        let turn = fmath::hypot(g[0], g[1]);
        // each part to a few units of its terms, the directions' rounding (their factors' over the
        // product's length) in it
        let e_turn = up(16.0 * eps * (1.0 + share) + 2.0 * charge / wide * share);
        // One ring, or as good as: no curve to give.
        if turn <= 1024.0 * e_turn {
            return None;
        }
        let e_phi = up(2.0 * e_turn / turn + 4.0 * eps);
        let phi = fmath::atan2(g[1], g[0]);
        // the sign of `G` at the far side, enclosed
        let one = Ivl::from(1.0);
        let (m, ratio) = (about(turn, e_turn), Ivl::from(big) / Ivl::from(small));
        let (_, cos) = about(phi, e_phi).sin_cos();
        let far = one - Ivl::from(2.0) * m * cos + m * m * (one - ratio * ratio);
        let two = far.is_positive();
        if !two && !(-far).is_positive() {
            return None;
        }
        // Both centres of an exact pair lie on one line along `ex`; the second of the computed
        // axes stands `pass` and its rounding from it.
        let turned = if exact {
            up(2.0 * (pass + few) / o.length() * (big + small))
        } else {
            0.0
        };
        let bends = |big: f64, small: f64| (1.0 / small).max(1.0 / (big - small));
        Some(Self {
            swap,
            c: aa.o + ex * big,
            a: aa,
            b: ab,
            ex,
            ey,
            ez,
            big,
            small,
            phi,
            turn,
            e_phi,
            e_turn,
            two,
            charge,
            turned,
            kappa: bends(big, small) + bends(wide, thick),
            d2: [ta.second_partials_most(), tb.second_partials_most()],
            bar,
            nodes: Vec::new(),
        })
    }

    /// `r / (R |g|)` and its rounding.
    fn lam(&self) -> (f64, f64) {
        let lam = self.small / self.turn;
        (
            lam,
            up(lam * (2.0 * self.e_turn / self.turn + 2.0 * f64::EPSILON)),
        )
    }

    /// The curve's point at `t` on `way` in `ex, ey, ez`: the middle of its enclosure, and how far it
    /// may be from the form's (module docs, "Bounds"); infinitely far where a root's argument may
    /// reach zero.
    fn place_of(&self, t: f64, way: Way) -> ([f64; 3], f64) {
        let at = if way.s == 0.0 {
            let (s, c) = Ivl::from(t).sin_cos();
            let r = Ivl::from(self.small);
            Some([c * r, Ivl::from(0.0), s * r])
        } else if way.s > 0.0 {
            self.loop_jets(t, t).map(|j| j.map(|j| j.0[0]))
        } else {
            self.round_jets(way.sigma, t, t).map(|j| j.map(|j| j.0[0]))
        };
        let Some(at) = at else {
            return ([0.0; 3], f64::INFINITY);
        };
        let mid = at.map(Ivl::mid);
        let off = at
            .into_iter()
            .zip(mid)
            .map(|(i, m)| (i.hi - m).max(m - i.lo));
        (mid, up(off.sum()))
    }

    fn point(&self, t: f64, way: Way) -> Pt {
        let ([x, y, z], off) = self.place_of(t, way);
        let p = self.c + self.ex * x + self.ey * y + self.ez * z;
        // the sizes of all that is summed: the first ring's centre, `R` out to the circle's, and the
        // place, each coordinate's sums and axes to 16 units of them (module docs, "Bounds")
        let o = self.a.o.to_vec().length();
        let round = up(16.0 * f64::EPSILON * (o + 2.0 * self.big + x.abs() + y.abs() + z.abs()));
        let res = up(self.a.distance(&p).max(self.b.distance(&p)) + 4.0 * round);
        let read = if way.s == 0.0 { self.charge } else { 0.0 };
        Pt {
            t,
            way,
            w: y,
            p,
            st: self.a.steps(&p),
            sk: self.b.steps(&p),
            res,
            off: x,
            fe: up(off + round + self.turned + read),
        }
    }

    /// The node at the end of the tube's diameter `quarter` on from `phi`: on the circle where the
    /// computed `phi` puts it, so off the form's by `phi`'s rounding too.
    fn node(&self, quarter: f64) -> Pt {
        let n = self.point(self.phi + quarter, CIRCLE);
        Pt {
            fe: up(n.fe + self.small * self.e_phi),
            ..n
        }
    }

    /// The angles from `a` to `b` on their curve: where they start, and how far on, as far as their
    /// own rounding may make it.
    fn over(&self, a: &Pt, b: &Pt) -> (f64, f64) {
        let from = self.place(a, b);
        let dt = wrap(self.place(b, a) - from, TAU);
        (from, dt + dt.signum() * 16.0 * f64::EPSILON * TAU)
    }

    /// A bound on `|p''|` in the walk's parameter along `way` from `t0` to `t1` (module docs,
    /// "Bounds"); infinite where a root's argument may reach zero.
    fn curvature(&self, way: Way, t0: f64, t1: f64) -> f64 {
        if way.s == 0.0 {
            return up(self.small);
        }
        let jets = if way.s > 0.0 {
            self.loop_jets(t0.min(t1), t0.max(t1))
        } else {
            self.round_jets(way.sigma, t0.min(t1), t0.max(t1))
        };
        jets.map_or(f64::INFINITY, |j| {
            let [x, y, z] = j.map(|j| j.0[2].mag());
            let most = up(fmath::hypot(fmath::hypot(x, y), z) * (1.0 + 4.0 * f64::EPSILON));
            if most.is_finite() {
                most
            } else {
                f64::INFINITY
            }
        })
    }

    /// `x, y, z` of the one loop over its angle from `lo` to `hi`.
    fn loop_jets(&self, lo: f64, hi: f64) -> Option<[Jet; 3]> {
        let f = Ivl::from;
        let (lam, e_lam) = self.lam();
        let lam = about(lam, e_lam);
        let (sp, cp) = about(self.phi, self.e_phi).sin_cos();
        let base = Ivl::from(self.phi) + Ivl::from(FRAC_PI_2);
        let (s, c) = (Ivl::new(lo, hi) - base).sin_cos();
        let (r, big) = (f(self.small), f(self.big));
        let sin = Jet([s, c, -s]);
        let cos = Jet([c, -s, -c]);
        let ss = sin.times(sin);
        let sin_psi = cos.times(Jet::constant(f(1.0)).plus(ss).root()?);
        let cv = ss.scaled(cp).plus(sin_psi.scaled(-sp));
        let sv = sin_psi.scaled(cp).plus(ss.scaled(sp));
        let x = cv.scaled(r);
        let inner = Jet::constant(big).plus(x).plus(ss.scaled(-lam)).scaled(lam);
        Some([
            x.plus(ss.scaled(-(f(2.0) * lam))),
            sin.times(inner.root()?).scaled(f(2.0)),
            sv.scaled(r),
        ])
    }

    /// `x, y, z` of the loop round the ring on the side `sigma` over `u` from `lo` to `hi`.
    fn round_jets(&self, sigma: f64, lo: f64, hi: f64) -> Option<[Jet; 3]> {
        let f = Ivl::from;
        let (sp, cp) = about(self.phi, self.e_phi).sin_cos();
        let (s, c) = Ivl::new(lo, hi).sin_cos();
        let (r, big) = (f(self.small), f(self.big));
        let ratio = big / r;
        let (sin, cos) = (Jet([s, c, -s]), Jet([c, -s, -c]));
        let turn = about(self.turn, self.e_turn);
        let one = Jet::constant(f(1.0));
        let back = one.plus(cos.scaled(f(-1.0)));
        let m = back.scaled(turn * f(0.5));
        let mm = m.times(m);
        let g = one
            .plus(m.scaled(-(f(2.0) * cp)))
            .plus(mm.scaled(f(1.0) - ratio * ratio));
        let root = g.root()?.scaled(f(sigma));
        let e = [Jet::constant(cp).plus(m.scaled(f(-1.0))), Jet::constant(sp)];
        let hh = one.plus(m.scaled(-(f(2.0) * cp))).plus(mm).inverse()?;
        let along = m.scaled(ratio);
        let less = e[1].times(root).scaled(f(-1.0));
        let cv = e[0].times(along).plus(less).times(hh);
        let sv = e[1].times(along).plus(e[0].times(root)).times(hh);
        let out = cv.scaled(r);
        let rho = Jet::constant(big).plus(out);
        // from the circle's centre: `rho cos u - R`
        let x = out.plus(rho.times(back).scaled(f(-1.0)));
        Some([x, rho.times(sin), sv.scaled(r)])
    }

    /// The sine of the angle between the rings' normals at `p`.
    fn sine(&self, p: &Pt) -> f64 {
        let (na, nb) = (self.a.normal(&p.p), self.b.normal(&p.p));
        let (la, lb) = (na.length(), nb.length());
        if la == 0.0 || lb == 0.0 {
            return 0.0;
        }
        (na.cross(nb).length() / (la * lb)).min(1.0)
    }
}

impl Walk for Joint<'_> {
    fn at(&self, t: f64, way: Way) -> Pt {
        self.point(t, way)
    }

    // a node's way is the circle's: the piece's is the other end's
    fn way(&self, a: &Pt, b: &Pt) -> Way {
        if a.way.s == 0.0 { b.way } else { a.way }
    }

    // a node's own angle is the tube's, which the one loop's is there too; a loop round the ring
    // leaves it at `u = 0`
    fn place(&self, a: &Pt, b: &Pt) -> f64 {
        if a.way.s == 0.0 && b.way.s < 0.0 {
            0.0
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
        let on = zip3(
            self.uvs(a),
            self.uvs(b),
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
        let (from, dt) = self.over(a, b);
        let bend = self.curvature(self.way(a, b), from, from + dt);
        if bend.is_finite() {
            to = to.min(up(near + 0.125 * bend * dt * dt + a.fe.max(b.fe)));
        }
        // Of a pair read as the form's, a crossing of the two as stored stands within `2 d / m` of
        // the form's curve, `d` the charge and `m` the least sine about it (`tube`'s docs,
        // "Crossings of a pair so read").
        let cross = if self.told() {
            to
        } else {
            let (s0, d) = (self.sine(a).min(self.sine(b)), self.charge);
            let len = (b.p - a.p).length();
            let m = s0 - self.kappa * (len + to + 4.0 * d / s0);
            if s0 > 0.0 && m >= 0.5 * s0 {
                up(to + 2.0 * d / m)
            } else {
                f64::INFINITY
            }
        };
        Bounds { on, to, cross }
    }

    // By the curve's own second derivative (module docs, "Bounds"). The shared circle is one tube
    // circle of each of the form's rings, gone round one way: a rod that starts there has it along a
    // side of its window, which hides none of it. On the second ring as stored its `u` may stray by
    // `charge`, which the circle's points state in their own error, the allowance of a `still`
    // coordinate (module docs, "Numbers that are rounded").
    fn course(&self, a: &Pt, b: &Pt, _: bool) -> Course {
        let way = self.way(a, b);
        let (from, dt) = self.over(a, b);
        let bend = self.curvature(way, from, from + dt);
        let touch = way.s == 0.0;
        Course {
            off: up(0.125 * bend * dt * dt + a.fe.max(b.fe)),
            long: f64::INFINITY,
            still: [[touch, false]; 2],
            steady: [[false, touch]; 2],
            ends: f64::INFINITY,
        }
    }

    fn bar(&self) -> f64 {
        self.bar
    }

    fn normals(&self, p: &Pt) -> [Vec3; 2] {
        [self.a.normal(&p.p), self.b.normal(&p.p)]
    }

    fn told(&self) -> bool {
        self.charge == 0.0
    }

    fn read_across(&self) -> f64 {
        self.charge
    }

    fn base(&self) -> f64 {
        0.0
    }

    fn swapped(&self) -> bool {
        self.swap
    }

    // the rings touch along the circle and cross along the rest
    fn contact(&self, vs: &[RunPt]) -> bool {
        vs.iter().all(|v| v.pt.way.s == 0.0)
    }
}

/// Whether the pair is this module's: two ring tori that share a tube circle to their numbers'
/// rounding (module docs). Decided from the surfaces alone, and alike in both orders.
pub(super) fn tangent(a: &Surface, b: &Surface, stored: f64, bar: f64) -> bool {
    Joint::of(a, b, stored, bar).is_some()
}

/// Where two ring tori that share a tube circle meet within the extents (module docs); `None` for
/// any other pair, or where a span cannot meet `bar` (the general method answers then).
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
    let Some(mut pair) = Joint::of(a, b, stored, bar) else {
        return Ok(None);
    };
    let phi = pair.phi;
    let nodes = vec![pair.node(FRAC_PI_2), pair.node(-FRAC_PI_2)];
    pair.nodes.clone_from(&nodes);
    let piece = |way: Way, d0: f64, d1: f64, ends: [usize; 2]| {
        let seg = Seg {
            side: 1.0,
            way,
            d0,
            d1,
        };
        (vec![seg], Some(ends))
    };
    let (up_at, down_at) = (phi + FRAC_PI_2, phi + FRAC_PI_2 + PI);
    let mut cuts = vec![
        piece(CIRCLE, phi - FRAC_PI_2, up_at, [1, 0]),
        piece(CIRCLE, up_at, down_at, [0, 1]),
    ];
    if pair.two {
        cuts.push(piece(round(1.0), 0.0, TAU, [0, 0]));
        cuts.push(piece(round(-1.0), 0.0, TAU, [1, 1]));
    } else {
        cuts.push(piece(LOOP, up_at, down_at, [0, 1]));
        cuts.push(piece(LOOP, down_at, up_at + TAU, [1, 0]));
    }
    let ext = if pair.swap { [be, ae] } else { [ae, be] };
    traced(&pair, cuts, &nodes, &[], ext, [a, b], budget, stop)
}
