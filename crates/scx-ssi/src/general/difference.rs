// Written for solidcorex. Apache-2.0.
//! The difference of two spindle tori's implicit forms (rows PF7135, PF7136): the field one
//! spindle part's crossing with another is traced on.
//!
//! With `y = x - o_A`, a torus's form is `F = S^2 - 4 R^2 rho^2`, `S = |y|^2 + R^2 - r^2`,
//! `rho` the distance from its axis. On `A` itself `F_A = 0`, so there `F_B = 0` exactly where
//!
//! `D = F_B - F_A = 0`,
//!
//! and `D` is a cubic at every angle: the quartic terms are equal. Two spindles a hair apart
//! have `F_B` tiny all over `A`, a difference of terms of the size of `r^4`, and its rounding
//! hides the curve. Every coefficient of `D` is itself a difference of the two definitions, is
//! formed exactly here ([`Expansion`]) and rounded once, so `D` over its own size is known to a
//! few units in its last place however near the two are. There is one form for the whole
//! family, from a hair to square axes; nothing here asks whether radii, centres or axes agree.
//!
//! With `d = o_B - o_A`, the axes `a` and `b` (of any length), `N = |a|^2 |b|^2` and
//! `s = |d|^2 + (R_B^2 - R_A^2) - (r_B^2 - r_A^2)`,
//!
//! `N D = (l . y + k) |y|^2 + y . Q y + m . y + c`,
//!
//! | coefficient | value |
//! |---|---|
//! | `l` | `-4 N d` |
//! | `k` | `2 N s` |
//! | `Q` | `4 N d d' + 4 R_B^2 \|a\|^2 b b' - 4 R_A^2 \|b\|^2 a a' - 4 N (R_B^2 - R_A^2) I` |
//! | `m` | `4 N (2 R_B^2 - s - R_A^2 + r_A^2) d - 8 R_B^2 \|a\|^2 (b . d) b` |
//! | `c` | `N (s^2 + 2 (R_A^2 - r_A^2) s - 4 R_B^2 \|d\|^2) + 4 R_B^2 \|a\|^2 (b . d)^2` |
//!
//! all times one power of two that brings the largest term at the tori's size near 1.
//!
//! # What the zeros are of
//!
//! `D` is the recorded tori's. The surface traced lies within a proved distance of its own
//! torus (`within`, and its net's own bound), and moves the zero by that distance times `|grad
//! D|`, which is of `D`'s own size: that is the field path's `exact`. It is never divided by the
//! difference of the two tori.
//!
//! `F_B` vanishes on the apple and on the lemon. Which one a point is by is told by the sign of
//! `S_B` (`S = +2 R rho` on the apple, `-2 R rho` on the lemon), equal only at the two apexes.
//! `D`'s sign does not tell inside from outside: it is positive in the lemon and again outside
//! the apple. [`SpindlePair::inside`] does.

use std::cmp::Ordering;
use std::f64::consts::PI;

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_num::expansion::Expansion;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{SpindleTorus, TorusPart};

use super::implicit::times;
use super::net::up;
use super::spindle_arc::{Fold, NECK};

/// Two spindle parts' recorded tori, in the caller's order: what the general intersector traces
/// such a pair by (the difference of their forms), beside the nets it reads the faces through.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpindlePair {
    tori: [SpindleTorus; 2],
    /// How far each net may lie from the surface it stands for.
    gap: [f64; 2],
    /// [`Self::gap`] before the nets were moved to a frame of their own: what decides whether the
    /// form has its nodes ([`Difference::with_nodes`]), the same in every frame.
    recorded: [f64; 2],
    /// The nets' frame, in the tori's: the nets are moved by minus this. The tori stay where
    /// they were recorded, so the difference of their centres is never rounded.
    frame: Vec3,
}

/// A place where the two parts of a [`SpindlePair`] touch ([`SpindlePair::touches`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Touch {
    /// The place.
    pub at: Point3,
    /// Whether the crossing's two branches pass each other there, too far apart to be read as
    /// meeting in one node ([`NECK`]).
    pub open: bool,
}

/// The places round the widest circle [`SpindlePair::touches`] starts from: two parts have at most
/// a few touches, and the first and the one across from it are the two of parts about one centre.
const STARTS: u32 = 8;

/// The axis with one of its two signs, the same for both (the first component not 0
/// positive): a torus turned end over end is itself.
fn one_way(a: Vec3) -> [f64; 3] {
    let v = [a.x, a.y, a.z];
    let down = v.iter().find(|x| **x != 0.0).is_some_and(|x| *x < 0.0);
    if down { v.map(|x| -x) } else { v }
}

/// The radius of a part's widest circle.
fn widest(t: &SpindleTorus) -> f64 {
    match t.part {
        TorusPart::Lemon => t.minor - t.major,
        TorusPart::Apple => t.minor + t.major,
    }
}

/// How far a torus's two apexes stand from its centre.
fn apex(t: &SpindleTorus) -> f64 {
    ((t.minor - t.major) * (t.minor + t.major)).sqrt()
}

impl SpindlePair {
    /// The pair of `tori`, whose nets lie within `gap` of the surfaces. `None` for a torus that
    /// is no spindle (`0 < R < r` finite, an axis unit to `1e-6`).
    #[must_use]
    pub fn new(tori: [SpindleTorus; 2], gap: [f64; 2]) -> Option<Self> {
        let sound = |t: &SpindleTorus| {
            let ok = t.major > 0.0 && t.minor > t.major && t.minor.is_finite();
            let at = [t.origin.x, t.origin.y, t.origin.z];
            ok && at.iter().all(|x| x.is_finite())
                && (t.axis.length_squared() - 1.0).abs() <= 1e-6
                && t.within >= 0.0
                && t.within.is_finite()
        };
        (tori.iter().all(sound) && gap.iter().all(|g| *g >= 0.0 && g.is_finite())).then_some(Self {
            tori,
            gap,
            recorded: gap,
            frame: Vec3::ZERO,
        })
    }

    /// The pair the other way round.
    #[must_use]
    pub const fn turned(&self) -> Self {
        let ([a, b], [x, y], [p, q]) = (self.tori, self.gap, self.recorded);
        Self {
            tori: [b, a],
            gap: [y, x],
            recorded: [q, p],
            frame: self.frame,
        }
    }

    /// The pair with its nets moved by `-c`, each at most `moved` from its exact place there.
    pub(super) fn framed(&self, c: Vec3, moved: [f64; 2]) -> Self {
        let ([x, y], [p, q]) = (self.gap, moved);
        Self {
            frame: c,
            gap: [up(x + p), up(y + q)],
            ..*self
        }
    }

    /// The first torus's centre in the nets' frame, with the rounding of the move there.
    pub(super) fn centre(&self) -> ([f64; 3], f64) {
        let ([t, _], c) = (&self.tori, self.frame);
        let o = [(t.origin.x, c.x), (t.origin.y, c.y), (t.origin.z, c.z)];
        let at = o.map(|(x, c)| x - c);
        let off = o.iter().zip(at).fold(0.0_f64, |s, (&(x, c), y)| {
            let e = Expansion::difference(x, c).sub(&Expansion::of(y));
            up(s + e.enclosure().mag())
        });
        (at, if off <= f64::MIN_POSITIVE { 0.0 } else { off })
    }

    /// Whether the pair is in its one order, decided by the two definitions alone (radii, then
    /// centre, then axis up to its sign, then the part), so that either order of the operands,
    /// and every trim of the same two supports, trace the same side by the same field.
    pub(super) fn in_order(&self) -> bool {
        let key = |t: &SpindleTorus| {
            let [x, y, z] = one_way(t.axis);
            let part = if t.part == TorusPart::Lemon { 1.0 } else { 0.0 };
            let o = t.origin;
            [t.major, t.minor, o.x, o.y, o.z, x, y, z, part]
        };
        let [a, b] = &self.tori;
        key(a)
            .iter()
            .zip(&key(b))
            .map(|(x, y)| x.total_cmp(y))
            .find(|o| o.is_ne())
            .is_none_or(Ordering::is_lt)
    }

    /// The two tori.
    pub const fn tori(&self) -> &[SpindleTorus; 2] {
        &self.tori
    }

    /// Where the two parts touch, in the world: the saddles of the form they are traced on, over
    /// the first part in their one order, at which the two stand within `zone` of each other. By
    /// each the two branches of the crossing meet or pass each other, and the two surfaces are one
    /// place there. Newton starts from [`STARTS`] places round the part's widest circle: two parts
    /// about one centre touch at the two of it square to both axes, and two that nearly are do by
    /// there. Evaluated, not proved. None for one torus twice.
    #[must_use]
    pub fn touches(&self, zone: f64) -> Vec<Touch> {
        let pair = if self.in_order() {
            *self
        } else {
            self.turned()
        };
        let [t, other] = pair.tori();
        let Some(d) = Difference::with_nodes(&pair) else {
            return Vec::new();
        };
        // The first place square to both axes, or to the axis and the centres' line.
        let a = t.axis * (1.0 / t.axis.length());
        let away = other.origin - t.origin;
        let Some(n) = [
            a.cross(other.axis),
            a.cross(away),
            a.cross(Vec3::X),
            a.cross(Vec3::Y),
        ]
        .into_iter()
        .find(|n| n.length() > 0.0) else {
            return Vec::new();
        };
        let n = n * (1.0 / n.length());
        let m = a.cross(n);
        // `u` about the axis from `n`, `v` along the meridian from the widest circle.
        let big = match t.part {
            TorusPart::Lemon => -t.major,
            TorusPart::Apple => t.major,
        };
        let jet = |uv: Point2| {
            let (su, cu) = fmath::sin_cos(uv.x);
            let (sv, cv) = fmath::sin_cos(uv.y);
            let (out, on) = (n * cu + m * su, m * cu - n * su);
            let (rho, rise) = (big + t.minor * cv, t.minor * sv);
            Some((
                t.origin + out * rho + a * rise,
                [on * rho, a * (t.minor * cv) - out * rise],
                [out * -rho, on * -rise, (out * cv + a * sv) * -t.minor],
            ))
        };
        let o = [t.origin.x, t.origin.y, t.origin.z];
        let mut found: Vec<Touch> = Vec::new();
        for k in 0..STARTS {
            let from = Point2::new(2.0 * PI * f64::from(k) / f64::from(STARTS), 0.0);
            let Some(f) = Fold::on(&d, o, jet, |uv| uv, from) else {
                continue;
            };
            // On the part itself, not past its apexes.
            if big + t.minor * fmath::cos(f.uv.y) <= 0.0 {
                continue;
            }
            let y = Vec3::new(f.p.x - o[0], f.p.y - o[1], f.p.z - o[2]).map(Ivl::from);
            let slope = (d.unit * d.field.slope(y)).lo;
            let near = f.g.abs() <= slope * zone && d.field.on_part(y);
            if near && found.iter().all(|x| x.at.distance(f.p) > zone) {
                found.push(Touch {
                    at: f.p,
                    open: f.neck > NECK * zone,
                });
            }
        }
        found
    }

    /// Whether the two are equal parts about one centre within `zone`: their centres, widest radii
    /// and lengths. Then both places they touch at are put on the form they are traced on, as nodes
    /// ([`Difference::with_nodes`]); a touch of any other pair is told from a gap or an overlap by
    /// rounding alone.
    #[must_use]
    pub fn alike(&self, zone: f64) -> bool {
        let [a, b] = &self.tori;
        a.part == b.part
            && a.origin.distance(b.origin) <= zone
            && (widest(a) - widest(b)).abs() <= zone
            && (apex(a) - apex(b)).abs() <= zone
    }

    /// Whether an apex of one part is an apex of the other within `zone`. The two surfaces meet
    /// there though the form's zeros run through no other place by it: two parts of one axis and one
    /// length and of different widths meet at their two apexes alone.
    #[must_use]
    pub fn share_an_apex(&self, zone: f64) -> bool {
        let [a, b] = self.tori.each_ref().map(|t| {
            let to = t.axis * (apex(t) / t.axis.length());
            [t.origin + to, t.origin - to]
        });
        a.iter().any(|p| b.iter().any(|q| p.distance(*q) <= zone))
    }

    /// How far `node` lies from the meridian of part `k` through the point `p` of it off the axis:
    /// from the meridian's half plane.
    #[must_use]
    pub fn off_meridian(&self, node: Point3, k: usize, p: Point3) -> f64 {
        let Some(t) = self.tori.get(k) else {
            return f64::INFINITY;
        };
        let a = t.axis * (1.0 / t.axis.length());
        let out = |p: Point3| {
            let w = p - t.origin;
            w - a * w.dot(a)
        };
        let (w, to) = (out(node), out(p));
        if w.dot(to) > 0.0 {
            w.cross(to).length() / to.length()
        } else {
            w.length()
        }
    }

    /// How far from `node`, a place the two touch at, the meridians through the points `on` (one of
    /// each part, off its axis) cross each other there, read in the plane both are tangent to:
    /// infinite where the axes are parallel, whose meridians by a touch are one line or never meet.
    #[must_use]
    pub fn meridians_cross_by(&self, node: Point3, on: [Point3; 2]) -> f64 {
        let [ta, tb] = &self.tori;
        let [a, b] = [ta, tb].map(|t| t.axis * (1.0 / t.axis.length()));
        let (sine, cosine) = (a.cross(b).length(), a.dot(b));
        if sine == 0.0 {
            return f64::INFINITY;
        }
        // Each meridian's distance from the node, signed round the parts' one normal there.
        let out = node - ta.origin;
        let out = out - a * out.dot(a);
        let side = |(k, t, x, p): (usize, &SpindleTorus, Vec3, Point3)| {
            let off = self.off_meridian(node, k, p);
            off.copysign((p - t.origin).dot(x.cross(out)))
        };
        let [pa, pb] = on;
        let (x, y) = (side((0, ta, a, pa)), side((1, tb, b, pb)));
        (x * x + y * y - 2.0 * x * y * cosine).max(0.0).sqrt() / sine
    }

    /// How far `node` lies from the parallel of part `k` at `rise` along the axis from its
    /// widest circle: from the parallel's plane.
    #[must_use]
    pub fn off_parallel(&self, node: Point3, k: usize, rise: f64) -> f64 {
        let Some(t) = self.tori.get(k) else {
            return f64::INFINITY;
        };
        ((node - t.origin).dot(t.axis) / t.axis.length() - rise).abs()
    }

    /// The distance within which two places on the parts are one by rounding alone, as the general
    /// method reads a node on a line of a net ([`super::touch_end::rounding`]), at the largest
    /// coordinate either part has.
    #[must_use]
    pub fn rounding(&self) -> f64 {
        let one = |t: &SpindleTorus| {
            let reach = apex(t).max(widest(t));
            let o = t.origin;
            o.x.abs().max(o.y.abs()).max(o.z.abs()) + reach
        };
        let [a, b] = &self.tori;
        super::touch_end::rounding(Point3::new(one(a).max(one(b)), 0.0, 0.0))
    }

    /// How near a node another place on its branches is read as the node itself, `reach` the
    /// coincidence: two node squares ([`super::field::NODE`]), or the rounding where that is more. A
    /// line of a net that crosses the branches nearer has its crossing in a square beside the
    /// node's own.
    #[must_use]
    pub fn one_place(&self, reach: f64) -> f64 {
        self.rounding().max(2.0 * super::field::NODE * reach)
    }

    /// How far each side's traced net may lie from its recorded torus.
    fn off(&self) -> [f64; 2] {
        self.off_by(self.gap)
    }

    /// [`Self::off`] for nets within `gap` of their surfaces.
    fn off_by(&self, [x, y]: [f64; 2]) -> [f64; 2] {
        let [a, b] = &self.tori;
        [up(a.within + x), up(b.within + y)]
    }

    /// An upper bound of the distance from any point of either part, whole, to the other: the one
    /// test of whether the two are one surface, the same both ways and for the pair as a whole.
    /// It reads the two definitions alone, so no trim, seam or patch can pass it by itself: where
    /// two parts cross, a strip beside the crossing is within any distance of the other, and the
    /// pair is still two surfaces.
    ///
    /// Turning one part about its centre onto the other's axis moves a point by at most the
    /// axes' difference times its distance from the centre, and moving its centre by the centres'
    /// distance; both are rigid, so they bound both ways. Then the two are compared along the same
    /// ray from the one centre. At the sine `s` to the axis a part's distance `t` there solves
    /// `(t s +- R)^2 + t^2 (1 - s^2) = r^2` (`+` the lemon), so `t +- R s = sqrt(r^2 - R^2 + R^2
    /// s^2)`, and its derivatives in `R` and `r` are at most `r / sqrt(r^2 - R^2)`. Both nets' own
    /// distances are added. Infinite for two different parts.
    #[must_use]
    pub fn apart_at_most(&self) -> f64 {
        let [a, b] = &self.tori;
        if a.part != b.part {
            return f64::INFINITY;
        }
        let i = Ivl::from;
        let d = Vec3::new(
            i(b.origin.x) - i(a.origin.x),
            i(b.origin.y) - i(a.origin.y),
            i(b.origin.z) - i(a.origin.z),
        );
        let unit = |v: Vec3| {
            let v = v.map(i);
            let n = v.norm();
            Vec3::new(v.x / n, v.y / n, v.z / n)
        };
        let (ua, ub) = (unit(a.axis), unit(b.axis));
        let lean = Vec3::new(ub.x - ua.x, ub.y - ua.y, ub.z - ua.z).norm().hi;
        let back = Vec3::new(ub.x + ua.x, ub.y + ua.y, ub.z + ua.z).norm().hi;
        let (big, small) = (a.major.max(b.major), a.minor.max(b.minor));
        let least = i(a.minor.min(b.minor)).square() - i(big).square();
        if least.lo <= 0.0 {
            return f64::INFINITY;
        }
        let reach = match a.part {
            TorusPart::Lemon => {
                let k =
                    |t: &SpindleTorus| ((i(t.minor) - i(t.major)) * (i(t.minor) + i(t.major))).hi;
                i(k(a).max(k(b))).sqrt()
            }
            TorusPart::Apple => i(big) + i(small),
        };
        let sizes = i((i(b.major) - i(a.major)).mag()) + i((i(b.minor) - i(a.minor)).mag());
        let [x, y] = self.off();
        (d.norm() + i(lean.min(back)) * reach + i(small) / least.sqrt() * sizes + i(x) + i(y)).hi
    }

    /// The side of torus `k`'s part the box `p` in space lies on, as a value negative inside the
    /// solid the part bounds and positive outside: `(rho +- R)^2 + h^2 - r^2`, `+` the lemon and
    /// `-` the apple. Not the difference's sign, which is positive both inside the lemon and past
    /// the apple.
    #[must_use]
    pub fn inside(&self, k: usize, p: Vec3<Ivl>) -> Ivl {
        let Some(t) = self.tori.get(k) else {
            return Ivl::whole();
        };
        let o = t.origin;
        let y = Vec3::new(
            p.x - Ivl::from(o.x),
            p.y - Ivl::from(o.y),
            p.z - Ivl::from(o.z),
        );
        let a = t.axis.map(Ivl::from);
        let h = y.dot(a);
        let up = h.square() / a.dot(a);
        let radial = y.x.square() + y.y.square() + y.z.square() - up;
        let rho = Ivl::new(radial.lo.max(0.0), radial.hi.max(0.0)).sqrt();
        let big = Ivl::from(t.major);
        let s = match t.part {
            TorusPart::Lemon => rho + big,
            TorusPart::Apple => rho - big,
        };
        s.square() + up - Ivl::from(t.minor).square()
    }
}

/// One coefficient: exact, and an interval that holds it.
#[derive(Clone, Debug, PartialEq)]
struct Coef {
    exact: Expansion,
    near: Ivl,
}

impl Coef {
    fn of(exact: Expansion) -> Self {
        let near = exact.enclosure();
        Self { exact, near }
    }
}

/// The box `y` grown by `by` every way.
fn grown(y: Vec3<Ivl>, by: f64) -> Vec3<Ivl> {
    let e = Ivl::new(-by, by);
    Vec3::new(y.x + e, y.y + e, y.z + e)
}

/// A torus in the coordinates `y = x - o_A`.
#[derive(Clone, Debug, PartialEq)]
struct Placed {
    centre: Vec3<Ivl>,
    axis: Vec3<Ivl>,
    big: Ivl,
    small: Ivl,
    part: TorusPart,
    /// How far the side's net may lie from the torus.
    off: f64,
}

impl Placed {
    /// `S = |y - centre|^2 + R^2 - r^2` over the box `y`, and `y - centre`.
    fn power(&self, y: Vec3<Ivl>) -> (Ivl, Vec3<Ivl>) {
        let w = Vec3::new(
            y.x - self.centre.x,
            y.y - self.centre.y,
            y.z - self.centre.z,
        );
        let s = w.x.square()
            + w.y.square()
            + w.z.square()
            + (self.big - self.small) * (self.big + self.small);
        (s, w)
    }

    /// A lower bound of the distance from the axis of every point within `reach` of the chord `ends`;
    /// `None` where none above 0 is proved. Square to the axis, a point is as far from it at least as
    /// it is along any one direction, which is least over a chord at one of its ends.
    fn off_axis(&self, ends: [[f64; 3]; 2], reach: f64) -> Option<f64> {
        let a = self.axis;
        let out = |[x, y, z]: [f64; 3]| {
            let w = Vec3::new(
                Ivl::from(x) - self.centre.x,
                Ivl::from(y) - self.centre.y,
                Ivl::from(z) - self.centre.z,
            );
            let h = a.dot(w) / a.dot(a);
            Vec3::new(w.x - h * a.x, w.y - h * a.y, w.z - h * a.z)
        };
        let [p, q] = ends.map(out);
        let mid = |p: Ivl, q: Ivl| Ivl::from(p.mid() + q.mid());
        let to = Vec3::new(mid(p.x, q.x), mid(p.y, q.y), mid(p.z, q.z));
        let long = to.norm();
        if long.lo <= 0.0 {
            return None;
        }
        let along = |v: Vec3<Ivl>| (v.dot(to) / long).lo;
        let least = (Ivl::from(along(p).min(along(q))) - Ivl::from(reach)).lo;
        (least > 0.0).then_some(least)
    }

    /// The most `F` changes by over a step of at most `way` from a point of the box `y`: its slopes
    /// over all the way.
    fn change(&self, y: Vec3<Ivl>, way: Ivl) -> Ivl {
        Ivl::from(self.slope(grown(y, way.hi)).hi) * way
    }

    /// `|grad F|` over the box `y`, enclosed.
    fn slope(&self, y: Vec3<Ivl>) -> Ivl {
        self.normal(y).norm()
    }

    /// `grad F = 4 S w - 8 R^2 (w - (a . w) a / |a|^2)` over the box `y`, enclosed: along the
    /// torus's normal at a point of it.
    fn normal(&self, y: Vec3<Ivl>) -> Vec3<Ivl> {
        let (s, w) = self.power(y);
        let a = self.axis;
        let h = a.dot(w) / a.dot(a);
        let (four, eight) = (Ivl::from(4.0) * s, Ivl::from(8.0) * self.big.square());
        let part = |w: Ivl, a: Ivl| four * w - eight * (w - h * a);
        Vec3::new(part(w.x, a.x), part(w.y, a.y), part(w.z, a.z))
    }

    /// The columns of `F`'s second derivatives over the box `y`, enclosed:
    /// `4 S I + 8 w w' - 8 R^2 (I - a a' / |a|^2)`.
    fn bend(&self, y: Vec3<Ivl>) -> [Vec3<Ivl>; 3] {
        let (s, w) = self.power(y);
        let a = self.axis;
        let aa = a.dot(a);
        let (four, eight) = (Ivl::from(4.0) * s, Ivl::from(8.0));
        let r = eight * self.big.square();
        let same =
            |w: Ivl, a: Ivl| four + eight * w.square() - r * (Ivl::from(1.0) - a.square() / aa);
        let cross = |wi: Ivl, wj: Ivl, ai: Ivl, aj: Ivl| eight * wi * wj + r * (ai * aj / aa);
        let (xy, xz, yz) = (
            cross(w.x, w.y, a.x, a.y),
            cross(w.x, w.z, a.x, a.z),
            cross(w.y, w.z, a.y, a.z),
        );
        [
            Vec3::new(same(w.x, a.x), xy, xz),
            Vec3::new(xy, same(w.y, a.y), yz),
            Vec3::new(xz, yz, same(w.z, a.z)),
        ]
    }

    /// Whether every point of the box `y` is proved farther than `d` from the torus's part, by
    /// the sign of `S`: it is at most 0 on the lemon and at least 0 on the apple, and changes by
    /// at most `(2 |w| + d) d` over a step of `d`.
    fn past_part(&self, y: Vec3<Ivl>, d: f64) -> bool {
        let (s, w) = self.power(y);
        let d = Ivl::from(d);
        let step = ((Ivl::from(2.0) * Ivl::from(w.norm().hi) + d) * d).hi;
        match self.part {
            TorusPart::Lemon => s.lo > step,
            TorusPart::Apple => s.hi < -step,
        }
    }

    /// Whether `S` is proved of the part's own sign over the box.
    fn on_part(&self, y: Vec3<Ivl>) -> bool {
        let (s, _) = self.power(y);
        match self.part {
            TorusPart::Lemon => s.hi < 0.0,
            TorusPart::Apple => s.lo > 0.0,
        }
    }
}

/// The cubic `D` of a [`SpindlePair`] about its first torus's centre (module docs): the net
/// side is the first, the field side the second.
#[derive(Clone, Debug, PartialEq)]
pub(super) struct Difference {
    l: [Coef; 3],
    k: Coef,
    /// `Q`'s entries, in the order of [`ENTRIES`].
    q: [Coef; 6],
    m: [Coef; 3],
    c: Coef,
    /// What `F_B - F_A` was multiplied by.
    unit: Ivl,
    net: Placed,
    field: Placed,
    /// The most the form was moved by, over both tori ([`Self::with_nodes`]).
    moved: f64,
}

/// The indices of a symmetric matrix's entries: the diagonal first.
const ENTRIES: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

/// The exact dot product.
fn dot(a: &[Expansion; 3], b: &[Expansion; 3]) -> Expansion {
    a.iter()
        .zip(b)
        .fold(Expansion::default(), |s, (x, y)| s.add(&x.mul(y)))
}

/// The sum of `terms`; `None` past the Bernstein limit.
fn sum(terms: &[Bounded]) -> Option<Bounded> {
    let (first, rest) = terms.split_first()?;
    rest.iter().try_fold(first.clone(), |s, t| s.add(t).ok())
}

impl Difference {
    /// `D`'s degree.
    pub(super) const DEGREE: usize = 3;

    /// The difference of `pair`'s two forms, its second's less its first's. `None` where every
    /// coefficient is exactly 0 (one torus, on which there is nothing to trace), or where the
    /// sizes leave the doubles.
    pub(super) fn of(pair: &SpindlePair) -> Option<Self> {
        let [ta, tb] = pair.tori();
        let ex = Expansion::of;
        let v = |p: Vec3| [ex(p.x), ex(p.y), ex(p.z)];
        let (oa, ob) = (ta.origin, tb.origin);
        let d = [
            Expansion::difference(ob.x, oa.x),
            Expansion::difference(ob.y, oa.y),
            Expansion::difference(ob.z, oa.z),
        ];
        let (a, b) = (v(ta.axis), v(tb.axis));
        let sq = |x: f64| ex(x).mul(&ex(x));
        let (ra2, rb2) = (sq(ta.major), sq(tb.major));
        let (sa2, sb2) = (sq(ta.minor), sq(tb.minor));
        let (na, nb) = (dot(&a, &a), dot(&b, &b));
        let n = na.mul(&nb);
        let dr = rb2.sub(&ra2);
        let dd = dot(&d, &d);
        let bd = dot(&b, &d);
        let s = dd.add(&dr).sub(&sb2.sub(&sa2));
        let ca = ra2.sub(&sa2);
        let (two, four) = (ex(2.0), ex(4.0));
        let four_n = four.mul(&n);
        let four_b = four.mul(&rb2).mul(&na);
        let four_a = four.mul(&ra2).mul(&nb);
        let l = d.each_ref().map(|d| four_n.mul(d).neg());
        let k = two.mul(&n).mul(&s);
        let at = |v: &[Expansion; 3], i: usize| v.get(i).cloned().unwrap_or_default();
        let q = ENTRIES.map(|(i, j)| {
            let e = four_n
                .mul(&at(&d, i))
                .mul(&at(&d, j))
                .add(&four_b.mul(&at(&b, i)).mul(&at(&b, j)))
                .sub(&four_a.mul(&at(&a, i)).mul(&at(&a, j)));
            if i == j { e.sub(&four_n.mul(&dr)) } else { e }
        });
        let along = four_n.mul(&two.mul(&rb2).sub(&s).sub(&ca));
        let turned = two.mul(&four_b).mul(&bd);
        let m = [0, 1, 2].map(|i| along.mul(&at(&d, i)).sub(&turned.mul(&at(&b, i))));
        let c = n
            .mul(
                &s.mul(&s)
                    .add(&two.mul(&ca).mul(&s))
                    .sub(&four.mul(&rb2).mul(&dd)),
            )
            .add(&four_b.mul(&bd).mul(&bd));
        // The largest term at the tori's size, and the power of two that brings it to 1..2.
        let size = ta.minor.max(tb.minor);
        let read = |x: &Expansion| x.enclosure().mag();
        let most = |x: &[Expansion]| x.iter().map(read).fold(0.0, f64::max);
        let top = [
            most(&l) * size * size * size,
            read(&k) * size * size,
            most(&q) * size * size,
            most(&m) * size,
            read(&c),
        ]
        .into_iter()
        .fold(0.0_f64, f64::max);
        let power = f64::from_bits(top.to_bits() & 0x7ff0_0000_0000_0000);
        let one = 1.0 / power;
        if !(top > 0.0 && top.is_finite() && power.is_normal() && one.is_normal()) {
            return None;
        }
        let one = ex(one);
        let coef = |x: &Expansion| Coef::of(x.mul(&one));
        let [off_a, off_b] = pair.off();
        let place = |t: &SpindleTorus, centre: [Ivl; 3], off: f64| {
            let [x, y, z] = centre;
            Placed {
                centre: Vec3::new(x, y, z),
                axis: t.axis.map(Ivl::from),
                big: Ivl::from(t.major),
                small: Ivl::from(t.minor),
                part: t.part,
                off,
            }
        };
        Some(Self {
            l: l.each_ref().map(coef),
            k: coef(&k),
            q: q.each_ref().map(coef),
            m: m.each_ref().map(coef),
            c: coef(&c),
            unit: n.mul(&one).enclosure(),
            net: place(ta, [Ivl::from(0.0); 3], off_a),
            field: place(tb, d.each_ref().map(Expansion::enclosure), off_b),
            moved: 0.0,
        })
    }

    /// The form the pair is traced on: [`Self::of`], with the two crossing nodes of two parts
    /// about one centre put on it where the definitions do not tell them from two necks.
    ///
    /// Two equal parts about one centre touch at the two points a widest radius from it along
    /// `a x b`, and their crossing's two branches meet there. Written in doubles the two are not
    /// quite equal, `D` at its saddle by such a point is some `g` and not 0, and the branches pass
    /// each other half a neck `sqrt(2 |g| / k)` off. `k` falls with the axes' angle: at `1e-5` rad
    /// a `g` of the tori's rounding opens a neck of `1e-5` mm, a knee as sharp in both
    /// branches. But where the sides' own recorded distances could move `D` by more than `g`,
    /// parts as near their definitions as these are have the node. So the form is moved by the one
    /// function linear in the place that is `-g` at each of the two saddles, less there than those
    /// distances. Every other zero moves by as little over the slope of `D`. Neither saddle is moved
    /// unless both are: a pair whose radii or centres differ by more has its necks as they are.
    ///
    /// The saddles are evaluated and the linear function's size over the parts is not compared with
    /// the distances but at the saddles: this is part of what [`Owed::BandNode`] owes.
    ///
    /// [`Owed::BandNode`]: scx_num::cert::Owed::BandNode
    pub(super) fn with_nodes(pair: &SpindlePair) -> Option<Self> {
        let d = Self::of(pair)?;
        Some(d.on_its_nodes(pair).unwrap_or(d))
    }

    /// The one form `pair` is traced on, [`Self::with_nodes`] of its one order
    /// ([`SpindlePair::in_order`]), read from the pair's first torus as the net side whichever of
    /// the two that order puts first; and the place its coordinates are read from, the centre of
    /// the torus it does. Its coefficients are the same for both orders of a pair: only the sides
    /// are changed about, whose margins do not ask for `D`'s sign.
    pub(super) fn traced(pair: &SpindlePair) -> Option<(Self, Point3)> {
        let ordered = pair.in_order();
        let one = if ordered { *pair } else { pair.turned() };
        let mut d = Self::with_nodes(&one)?;
        if !ordered {
            std::mem::swap(&mut d.net, &mut d.field);
        }
        let [first, _] = one.tori();
        Some((d, first.origin))
    }

    /// [`Self::with_nodes`]'s moved form; `None` where it is left as it is.
    fn on_its_nodes(&self, pair: &SpindlePair) -> Option<Self> {
        let [ta, tb] = pair.tori();
        let a = ta.axis * (1.0 / ta.axis.length());
        let n = a.cross(tb.axis);
        let n = n * (1.0 / n.length());
        let ring = match ta.part {
            TorusPart::Lemon => ta.minor - ta.major,
            TorusPart::Apple => ta.minor + ta.major,
        };
        // The nets' distances as recorded, in whatever frame the pair is traced.
        let [net, field] = pair.off_by(pair.recorded);
        let recorded = Self {
            net: Placed {
                off: net,
                ..self.net.clone()
            },
            field: Placed {
                off: field,
                ..self.field.clone()
            },
            ..self.clone()
        };
        // `D` at its saddle by the point at `side` of the widest circle.
        let saddle = |side: f64| -> Option<f64> {
            let p = n * (side * ring);
            let y = [p.x, p.y, p.z];
            let (g, dg) = self.at(y);
            // Along the axis the surface bends by the arc's radius, round it by the ring's.
            let (up_axis, round, inward) = (a, a.cross(n), n * -side);
            let bend = |x: Vec3, z: Vec3, k: f64| self.second(y, x, z) + dg.dot(inward) * k;
            let (h00, h01, h11) = (
                bend(up_axis, up_axis, 1.0 / ta.minor),
                bend(up_axis, round, 0.0),
                bend(round, round, 1.0 / ring),
            );
            let (t0, t1) = (dg.dot(up_axis), dg.dot(round));
            let det = h00 * h11 - h01 * h01;
            // The step to the saddle, and `D`'s change along it.
            let g = g - 0.5 * (h11 * t0 * t0 - 2.0 * h01 * t0 * t1 + h00 * t1 * t1) / det;
            let told = recorded.margins(y.map(Ivl::from), 0.0, 0.0).0;
            (det < 0.0 && g.abs() <= told).then_some(g)
        };
        let (g0, g1) = (saddle(1.0)?, saddle(-1.0)?);
        // `-g0` at `ring n` and `-g1` at `-ring n`.
        let c = -0.5 * (g0 + g1);
        let m = n * (-0.5 * (g0 - g1) / ring);
        let by = |coef: &Coef, x: f64| Coef::of(coef.exact.add(&Expansion::of(x)));
        let [m0, m1, m2] = &self.m;
        let reach = 2.0 * (ta.major + ta.minor).max(tb.major + tb.minor);
        Some(Self {
            c: by(&self.c, c),
            m: [by(m0, m.x), by(m1, m.y), by(m2, m.z)],
            moved: up(c.abs() + up(m.length() * reach)),
            ..self.clone()
        })
    }

    /// `W^3 D(c + z / W)` for `z` a net's local coordinates about the exact point `c` and `W`
    /// its weights: the Taylor terms at `c`, their coefficients exact and rounded once.
    pub(super) fn about(
        &self,
        z: &[Bounded; 3],
        w: &Bounded,
        c: &[Expansion; 3],
    ) -> Option<Bounded> {
        let two = Expansion::of(2.0);
        let l = self.l.each_ref().map(|x| x.exact.clone());
        let [xx, yy, zz, xy, xz, yz] = self.q.each_ref().map(|x| &x.exact);
        let qc = [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]].map(|r| {
            r.iter()
                .zip(c)
                .fold(Expansion::default(), |s, (q, c)| s.add(&q.mul(c)))
        });
        let cc = dot(c, c);
        let lc = dot(&l, c).add(&self.k.exact);
        let mut at_c = lc.mul(&cc).add(&dot(&qc, c)).add(&self.c.exact);
        let mut grad = [(); 3].map(|()| Expansion::default());
        for ((((g, l), c), q), m) in grad.iter_mut().zip(&l).zip(c).zip(&qc).zip(&self.m) {
            at_c = at_c.add(&m.exact.mul(c));
            *g = l
                .mul(&cc)
                .add(&two.mul(&lc).mul(c))
                .add(&two.mul(q))
                .add(&m.exact);
        }
        let [z0, z1, z2] = z;
        let along = |x: &[Expansion; 3]| -> Option<Bounded> {
            let [x0, x1, x2] = x;
            sum(&[times(z0, x0)?, times(z1, x1)?, times(z2, x2)?])
        };
        let sq = |b: &Bounded| b.mul(b).ok();
        let size = sum(&[sq(z0)?, sq(z1)?, sq(z2)?])?;
        let lz = along(&l)?;
        let mut second = vec![times(&size, &lc)?, lz.mul(&along(c)?).ok()?.scale(2.0)];
        for (q, (i, j)) in self.q.iter().zip(ENTRIES) {
            let zz = z.get(i)?.mul(z.get(j)?).ok()?;
            let zz = times(&zz, &q.exact)?;
            second.push(if i == j { zz } else { zz.scale(2.0) });
        }
        let w2 = sq(w)?;
        let g = sum(&[
            times(&w2.mul(w).ok()?, &at_c)?,
            along(&grad)?.mul(&w2).ok()?,
            sum(&second)?.mul(w).ok()?,
            lz.mul(&size).ok()?,
        ])?;
        g.is_finite().then_some(g)
    }

    /// The coefficients rounded once each: `l`, `k`, `Q`'s entries, `m` and `c`.
    fn near(&self) -> ([f64; 3], f64, [f64; 6], [f64; 3], f64) {
        let v = |c: &Coef| c.near.mid();
        (
            self.l.each_ref().map(v),
            v(&self.k),
            self.q.each_ref().map(v),
            self.m.each_ref().map(v),
            v(&self.c),
        )
    }

    /// `D` and its gradient at `y`, evaluated (nothing is proved of them).
    pub(super) fn at(&self, y: [f64; 3]) -> (f64, Vec3) {
        let (l, k, [xx, yy, zz, xy, xz, yz], m, c) = self.near();
        let [y0, y1, y2] = y;
        let dot = |a: [f64; 3]| a[0] * y0 + a[1] * y1 + a[2] * y2;
        let q = [dot([xx, xy, xz]), dot([xy, yy, yz]), dot([xz, yz, zz])];
        let (line, size) = (dot(l) + k, dot(y));
        let v = line * size + dot(q) + dot(m) + c;
        let v3 = |[a, b, c]: [f64; 3]| Vec3::new(a, b, c);
        (v, v3(l) * size + (v3(y) * line + v3(q)) * 2.0 + v3(m))
    }

    /// `D`'s second derivative at `y` along `a` and `b`, evaluated.
    pub(super) fn second(&self, y: [f64; 3], a: Vec3, b: Vec3) -> f64 {
        let (l, k, [xx, yy, zz, xy, xz, yz], _, _) = self.near();
        let (l, y) = (Vec3::new(l[0], l[1], l[2]), Vec3::new(y[0], y[1], y[2]));
        let q = Vec3::new(
            xx * b.x + xy * b.y + xz * b.z,
            xy * b.x + yy * b.y + yz * b.z,
            xz * b.x + yz * b.y + zz * b.z,
        );
        2.0 * (l.dot(a) * y.dot(b) + l.dot(b) * y.dot(a) + (l.dot(y) + k) * a.dot(b) + a.dot(q))
    }

    /// `D` over the box `y`, enclosed.
    pub(super) fn value(&self, y: [Ivl; 3]) -> Ivl {
        let [y0, y1, y2] = y;
        let [l0, l1, l2] = self.l.each_ref().map(|c| c.near);
        let [m0, m1, m2] = self.m.each_ref().map(|c| c.near);
        let [xx, yy, zz, xy, xz, yz] = self.q.each_ref().map(|c| c.near);
        let two = Ivl::from(2.0);
        let (s0, s1, s2) = (y0.square(), y1.square(), y2.square());
        (l0 * y0 + l1 * y1 + l2 * y2 + self.k.near) * (s0 + s1 + s2)
            + (xx * s0 + yy * s1 + zz * s2)
            + two * (xy * (y0 * y1) + xz * (y0 * y2) + yz * (y1 * y2))
            + (m0 * y0 + m1 * y1 + m2 * y2)
            + self.c.near
    }

    /// `grad D` over the box `y`, enclosed.
    pub(super) fn gradient(&self, y: [Ivl; 3]) -> Vec3<Ivl> {
        let [y0, y1, y2] = y;
        let [l0, l1, l2] = self.l.each_ref().map(|c| c.near);
        let [m0, m1, m2] = self.m.each_ref().map(|c| c.near);
        let [xx, yy, zz, xy, xz, yz] = self.q.each_ref().map(|c| c.near);
        let two = Ivl::from(2.0);
        let line = l0 * y0 + l1 * y1 + l2 * y2 + self.k.near;
        let size = y0.square() + y1.square() + y2.square();
        let part = |l: Ivl, y: Ivl, q: Ivl, m: Ivl| l * size + two * (line * y + q) + m;
        Vec3::new(
            part(l0, y0, xx * y0 + xy * y1 + xz * y2, m0),
            part(l1, y1, xy * y0 + yy * y1 + yz * y2, m1),
            part(l2, y2, xz * y0 + yz * y1 + zz * y2, m2),
        )
    }

    /// The columns of `D`'s second derivatives over the box `y`, enclosed.
    fn bend(&self, y: [Ivl; 3]) -> [Vec3<Ivl>; 3] {
        let [l0, l1, l2] = self.l.each_ref().map(|c| c.near);
        let [xx, yy, zz, xy, xz, yz] = self.q.each_ref().map(|c| c.near);
        let two = Ivl::from(2.0);
        let [y0, y1, y2] = y;
        let line = two * (l0 * y0 + l1 * y1 + l2 * y2 + self.k.near);
        let same = |l: Ivl, y: Ivl, q: Ivl| two * (two * l * y + q) + line;
        let cross = |li: Ivl, yi: Ivl, lj: Ivl, yj: Ivl, q: Ivl| two * (li * yj + lj * yi + q);
        let (h01, h02, h12) = (
            cross(l0, y0, l1, y1, xy),
            cross(l0, y0, l2, y2, xz),
            cross(l1, y1, l2, y2, yz),
        );
        [
            Vec3::new(same(l0, y0, xx), h01, h02),
            Vec3::new(h01, same(l1, y1, yy), h12),
            Vec3::new(h02, h12, same(l2, y2, zz)),
        ]
    }

    /// Over the box `y` of points of the net side, whose net lies within `delta` of it, two
    /// margins of `|D|`:
    ///
    /// - past the first, the point is farther than `tol` from the field side's surface: within
    ///   `tol` of it, it is within `tol + off_B + delta` of the torus `B`, so `|F_B|` is at most
    ///   `|grad F_B|` times that, `|F_A|` is at most `|grad F_A| (off_A + delta)`, and `D = F_B -
    ///   F_A`;
    /// - within the second, it is within `tol` of it: `|F_B| <= |D| + |F_A|`, over the least
    ///   `|grad F_B|`, where the sign of `S_B` proves the box by the field side's own part; 0
    ///   where that is not proved.
    ///
    /// Both count what the form was moved by ([`Self::with_nodes`]), and take each gradient over all
    /// the way travelled, so over the box `y` grown by it: beside a tip it grows from 0.
    pub(super) fn margins(&self, y: [Ivl; 3], tol: f64, delta: f64) -> (f64, f64) {
        let [y0, y1, y2] = y;
        let y = Vec3::new(y0, y1, y2);
        let own = self
            .net
            .change(y, Ivl::from(self.net.off) + Ivl::from(delta));
        let off = Ivl::from(self.field.off) + Ivl::from(delta);
        let moved = Ivl::from(self.moved);
        let way = Ivl::from(tol) + off;
        let past = self.unit * (self.field.change(y, way) + own) + moved;
        let room = Ivl::from(tol) - off;
        let grown = grown(y, way.hi);
        let least = Ivl::from(self.field.slope(grown).lo.max(0.0));
        let within = self.unit * (least * room - own) - moved;
        let within = if room.lo > 0.0 && self.field.on_part(grown) {
            within.lo.max(0.0)
        } else {
            0.0
        };
        (up(past.hi), within)
    }

    /// How far `D` may be from the field side's form at a point of the box `y` within `off` of the
    /// first torus: `|F_A|`, at most `|grad F_A| off`.
    pub(super) fn own_margin(&self, y: [Ivl; 3], off: f64) -> f64 {
        let [y0, y1, y2] = y;
        let own = self.net.change(Vec3::new(y0, y1, y2), Ivl::from(off));
        up((self.unit * own).hi)
    }

    /// Whether every zero of the field side's form in the box `y` is proved on the side's own part.
    pub(super) fn on_field_part(&self, y: [Ivl; 3]) -> bool {
        let [y0, y1, y2] = y;
        self.field.on_part(Vec3::new(y0, y1, y2))
    }

    /// Whether every point of the net side in the box `y` is proved farther than `tol` from the
    /// field side's part, being by its torus's other part.
    pub(super) fn by_other_part(&self, y: [Ivl; 3], tol: f64, delta: f64) -> bool {
        let [y0, y1, y2] = y;
        let d = up(tol + up(self.field.off + delta));
        self.field.past_part(Vec3::new(y0, y1, y2), d)
    }

    /// Whether a curve of `D`'s zeros on the net side, `known` to pass within a distance of one place,
    /// is proved farther than `tol` from the field side's part all along, being on its torus's
    /// other part. The curve lies within `reach` of the chords `line`, each its two ends in the
    /// form's frame, one after the other, and on the net to `delta`, a rounding: how well its
    /// place along the net is known is all in `reach` and in `known`.
    ///
    /// On the curve `|F_B|` is at most some `e`, what the net side stands off its own torus by, so
    /// `S^2 >= 4 R^2 rho^2 - e` there, `rho` the distance from the field side's axis: the two parts
    /// meet on the axis alone. Where `rho` stays above what makes that positive, `S` keeps along the
    /// whole curve the sign it is proved to have at the known place, however near the two parts are
    /// beside it, and `|S|` bounds the distance from the field side's part as in
    /// [`Self::by_other_part`]. No box is read for `S` but that place's.
    pub(super) fn runs_on_other_part(
        &self,
        (at, by): ([f64; 3], f64),
        line: &[[[f64; 3]; 2]],
        reach: f64,
        tol: f64,
        delta: f64,
    ) -> bool {
        if line.is_empty() || !reach.is_finite() || !self.passes_other_part((at, by), tol, delta) {
            return false;
        }
        let about = Ivl::new(-reach, reach);
        let d = Ivl::from(up(tol + up(self.field.off + delta)));
        let two = Ivl::from(2.0);
        let own = Ivl::from(self.net.off) + Ivl::from(delta);
        line.iter().all(|&[p, q]| {
            let ([p0, p1, p2], [q0, q1, q2]) = (p, q);
            let over = |a: f64, b: f64| Ivl::new(a.min(b), a.max(b)) + about;
            let y = Vec3::new(over(p0, q0), over(p1, q1), over(p2, q2));
            let Some(rho) = self.field.off_axis([p, q], reach) else {
                return false;
            };
            let (_, w) = self.field.power(y);
            let e = self.net.change(y, own) + Ivl::from(self.moved) / self.unit;
            let least = ((two * self.field.big * Ivl::from(rho)).square() - e).lo;
            let step = ((two * Ivl::from(w.norm().hi) + d) * d).hi;
            least > 0.0 && step.is_finite() && Ivl::from(least).sqrt().lo > step
        })
    }

    /// Whether the net side within `by` of `at` is proved [by the other part](Self::by_other_part):
    /// where it is not, no curve through there [runs on that part](Self::runs_on_other_part).
    pub(super) fn passes_other_part(
        &self,
        (at, by): ([f64; 3], f64),
        tol: f64,
        delta: f64,
    ) -> bool {
        by.is_finite()
            && self.by_other_part(at.map(|x| Ivl::from(x) + Ivl::new(-by, by)), tol, delta)
    }

    /// An upper bound of `|D|` along the cubic of Bezier points `b` (in the coordinates `D` is
    /// written in, each within `off` of its place): `D` of it is a polynomial of degree 9,
    /// bounded by its Bernstein coefficients.
    pub(super) fn along(&self, b: &[[f64; 3]; 4], off: f64) -> Option<f64> {
        let [first, .., last] = b;
        let mid: Vec<f64> = first.iter().zip(last).map(|(a, b)| 0.5 * (a + b)).collect();
        let &[m0, m1, m2] = mid.as_slice() else {
            return None;
        };
        let m = [m0, m1, m2];
        let z = |i: usize| -> Option<Bounded> {
            let c = *m.get(i)?;
            let at: Vec<f64> = b.iter().filter_map(|p| p.get(i).map(|x| x - c)).collect();
            let size = at.iter().fold(0.0_f64, |s, x| s.max(x.abs()));
            Some(Bounded {
                f: Bernstein2::new(3, 0, at).ok()?,
                err: up(size * f64::EPSILON),
            })
        };
        let one = Bounded::exact(Bernstein2::constant(1.0));
        let g = self.about(&[z(0)?, z(1)?, z(2)?], &one, &m.map(Expansion::of))?;
        let top = super::zeros::range(&g).mag();
        let over = |i: usize| {
            b.iter()
                .filter_map(|p| p.get(i))
                .fold(Ivl::new(f64::INFINITY, f64::NEG_INFINITY), |h, &x| {
                    Ivl::new(h.lo.min(x - off), h.hi.max(x + off))
                })
        };
        let grad = self.gradient([over(0), over(1), over(2)]).norm();
        Some(up(top + up(grad.hi * off)))
    }

    /// A lower bound of the rate at which `D` grows along the net side's torus across a curve,
    /// on the plane normal to it, over the box `y`, for a curve whose directions there lie in
    /// `t`: on that plane the torus's section runs along `n x t`, `n` its normal, and `D`'s rate
    /// along it is `t . (grad D x n) / |n x t|`. `None` where its sign is not proved: with it,
    /// `D` is monotone along the section and has one zero on it at most. With an upper bound of
    /// `|grad D|`, and a lower bound of the sine between `n` and `t`: a point on the plane within
    /// `e` of the torus lies within `e` over it of the section, along the plane.
    pub(super) fn across(&self, y: [Ivl; 3], t: Vec3<Ivl>) -> Option<[f64; 3]> {
        let [y0, y1, y2] = y;
        // Beside a node `grad D` is nearly along `n` and both turn with the place far faster than
        // the angle between them, so `grad D x n` is enclosed by its own mean value form: its
        // value at the box's middle, and its derivatives over the box, where the two cancel.
        let v = |[a, b, c]: [Ivl; 3]| Vec3::new(a, b, c);
        let mid = y.map(|x| Ivl::from(x.mid()));
        let [m0, m1, m2] = mid;
        let step = [y0 - m0, y1 - m1, y2 - m2];
        let (n0, g0) = (self.net.normal(v(mid)), self.gradient(mid));
        let (nb, gb) = (self.net.bend(v(y)), self.bend(y));
        let over = |at: Vec3<Ivl>, by: &[Vec3<Ivl>; 3]| {
            by.iter().zip(step).fold(at, |s, (c, d)| {
                Vec3::new(s.x + c.x * d, s.y + c.y * d, s.z + c.z * d)
            })
        };
        let (n, g) = (over(n0, &nb), over(g0, &gb));
        let turned = |a: Vec3<Ivl>, b: Vec3<Ivl>| {
            Vec3::new(
                a.y * b.z - a.z * b.y,
                a.z * b.x - a.x * b.z,
                a.x * b.y - a.y * b.x,
            )
        };
        let [d0, d1, d2] = [0_usize, 1, 2].map(|k| match (gb.get(k), nb.get(k)) {
            (Some(&gk), Some(&nk)) => {
                let (p, q) = (turned(gk, n), turned(g, nk));
                Vec3::new(p.x + q.x, p.y + q.y, p.z + q.z)
            }
            _ => Vec3::new(Ivl::from(0.0), Ivl::from(0.0), Ivl::from(0.0)),
        });
        let turn = over(turned(g0, n0), &[d0, d1, d2]);
        let rate = t.dot(turn);
        let least = if rate.lo > 0.0 { rate.lo } else { -rate.hi };
        let size = Ivl::from(n.norm().hi) * Ivl::from(t.norm().hi);
        let m = (Ivl::from(least) / size).lo;
        let turn = Vec3::new(
            n.y * t.z - n.z * t.y,
            n.z * t.x - n.x * t.z,
            n.x * t.y - n.y * t.x,
        );
        let sine = (Ivl::from(turn.norm().lo) / size).lo;
        (m > 0.0 && m.is_finite() && sine > 0.0).then_some([m, g.norm().hi, sine])
    }

    /// How far the net side may lie from its recorded torus.
    pub(super) const fn net_off(&self) -> f64 {
        self.net.off
    }
}

#[cfg(test)]
#[path = "tests/difference.rs"]
mod tests;
