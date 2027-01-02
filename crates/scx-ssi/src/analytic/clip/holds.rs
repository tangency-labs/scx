// Written for solidcorex. Apache-2.0.
//! Where the sides of the extents end a curve of the pair's own, and how far that is from where the
//! clip cuts the stored one (row PF6725).
//!
//! The clip reads a side as `w . p + c` in the world's coordinates, and `c` is rounded to them: far
//! from the origin by many times what the pair's own numbers round. Where a side only grazes the
//! curve that height is divided by a small slope: 6.6e-8 of it at 5e8 moves an end by 1.8e-5. So
//! nothing here is read from `c`. A side is taken from the origin and the height its extent stores
//! ([`Limit`]), a curve from the axes and sizes of the walls as offsets from one place of them
//! ([`Own`]), the difference of the two origins exactly, and all of it as intervals rounded outward.
//! The clip's own cuts are asked only where they are, as the parameters the answer keeps.

use core::f64::consts::TAU;

use scx_num::certified::gamma;
use scx_num::expansion::Expansion;
use scx_num::fmath;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, Vec3};
use scx_num::wrap_angle;

use scx_surface::Surface;

use super::{Axes, Clip, Normal, Region, Revolved, Shape, Side, limits_of};

/// A vector, each coordinate within its interval.
pub(in crate::analytic) type Around = [Ivl; 3];

/// `w . p`.
pub(in crate::analytic) fn dot(w: Vec3, [x, y, z]: &Around) -> Ivl {
    x.times_point(w.x) + y.times_point(w.y) + z.times_point(w.z)
}

/// `a + b`.
pub(in crate::analytic) fn sum(a: &Around, b: &Around) -> Around {
    let ([ax, ay, az], [bx, by, bz]) = (*a, *b);
    [ax + bx, ay + by, az + bz]
}

/// `a s`.
pub(in crate::analytic) fn times(a: &Around, s: Ivl) -> Around {
    a.map(|x| x * s)
}

/// `|a|`.
pub(in crate::analytic) fn length([x, y, z]: &Around) -> Ivl {
    (x.square() + y.square() + z.square()).sqrt()
}

/// `p - q`, the difference itself exact.
fn from(p: Point3, q: Point3) -> Around {
    [(p.x, q.x), (p.y, q.y), (p.z, q.z)].map(|(p, q)| Expansion::difference(p, q).enclosure())
}

/// `p - q` of a stored vector.
fn less(p: Vec3, [x, y, z]: &Around) -> Around {
    [
        Ivl::from(p.x) - *x,
        Ivl::from(p.y) - *y,
        Ivl::from(p.z) - *z,
    ]
}

/// A curve of the pair's own as offsets from [`Own::base`], in the parameter of the [`Shape`] stored for it.
#[derive(Clone, Copy, Debug)]
pub(in crate::analytic) enum Course {
    /// `o + t d`, both extents within `reach` of its `o`.
    Line { o: Around, d: Around, reach: f64 },
    /// `c + cos t a + sin t b`.
    Conic { c: Around, a: Around, b: Around },
}

/// A curve of the pair's own (module docs).
#[derive(Clone, Copy, Debug)]
pub(in crate::analytic) struct Own {
    pub(in crate::analytic) base: Point3,
    /// The most a place of a stored wall is from the wall this is a curve of.
    pub(in crate::analytic) rough: f64,
    pub(in crate::analytic) course: Course,
}

impl Own {
    /// The most the curve built of `shape` stands from this one at any parameter (on a line, within its
    /// reach): the stored place's rounding, the axes', and what building the curve squares them by.
    /// Not a number or infinite where `shape` is another kind of curve.
    pub(in crate::analytic) fn stray(&self, shape: &Shape) -> f64 {
        let place = |p: Point3, own: &Around| {
            let [x, y, z] = from(p, self.base);
            let [ox, oy, oz] = *own;
            length(&[x - ox, y - oy, z - oz]).hi
        };
        let up_to = 1.0 + gamma(16);
        match (&self.course, *shape) {
            (Course::Line { o, d, reach }, Shape::Line { o: at, d: along }) => {
                (place(at, o) + reach * (length(&less(along, d)).hi + gamma(16))) * up_to
            }
            (
                Course::Conic { c, a, b },
                Shape::Conic {
                    c: at,
                    a: long,
                    b: short,
                    ..
                },
            ) => {
                let size = long.length() + short.length();
                let square = 2.0 * long.dot(short).abs() / long.length();
                (place(at, c)
                    + length(&less(long, a)).hi
                    + length(&less(short, b)).hi
                    + square
                    + gamma(64) * size)
                    * up_to
            }
            _ => f64::INFINITY,
        }
    }
}

/// A side of an extent as the extent stores it: `w . (p - o) - h`, zero on the side.
#[derive(Clone, Copy, Debug)]
pub(in crate::analytic) struct Limit {
    pub(in crate::analytic) w: Vec3,
    o: Point3,
    h: f64,
    /// The most that is off zero on the stored wall's own rim there: its axes are unit and square
    /// only to the rounding.
    loose: f64,
}

impl Limit {
    /// The side as the clip cuts by it.
    fn side(&self) -> Side {
        Side::of(self.w, self.o, self.h)
    }

    /// The side's value at `base + p`.
    pub(in crate::analytic) fn at(&self, base: Point3, p: &Around) -> Ivl {
        let (w, o) = (self.w, self.o);
        let own = [(w.x, base.x, o.x), (w.y, base.y, o.y), (w.z, base.z, o.z)]
            .into_iter()
            .fold(Expansion::of(-self.h), |sum, (w, b, o)| {
                sum.add(&Expansion::of(w).mul(&Expansion::difference(b, o)))
            });
        own.enclosure() + dot(w, p) + Ivl::checked(-self.loose, self.loose)
    }
}

/// What a crossing sweeps: from which parameter and how far on.
type Sweep = [f64; 2];

impl Clip<'_> {
    /// The sides of both extents as they are stored, a place on a wall known to `rough`, in the order
    /// [`Clip::sides`] gives them. `None` for a kind other than a cylinder and a cone.
    ///
    /// A rim of a stored wall `O + h Z + f (c X + s Y)` is `h (Z . Z - 1) + f (c X + s Y) . Z` off the side at
    /// its height, and a seam `h w . Z + f w . (c X + s Y)` off the side at its angle, `w` square to `c X + s Y`
    /// but for the axes' own defects, its rounding and the angle's.
    pub(in crate::analytic) fn limits(&self, rough: f64) -> Option<Vec<Limit>> {
        let mut out = Vec::new();
        for part in [&self.a, &self.b] {
            let Region::Revolved { axes, kind, u, v } = &part.region else {
                return None;
            };
            let far = |[a, b]: [f64; 2]| a.abs().max(b.abs());
            let tall = far(*v) + self.tol;
            let radius = match (*kind, part.normal) {
                (Revolved::Cylinder, Normal::Kind(Surface::Cylinder(c))) => c.radius().mm(),
                (Revolved::Cone { r, k }, _) => r.abs() + k.abs() * tall,
                _ => return None,
            };
            let Axes { x, y, z, o } = *axes;
            let square = (x.dot(x) - 1.0).abs() + (y.dot(y) - 1.0).abs() + x.dot(y).abs();
            let (lean, long) = (x.dot(z).abs() + y.dot(z).abs(), (z.dot(z) - 1.0).abs());
            let loose = tall * (lean + long) + radius * (lean + 2.0 * square);
            // (A cone's apex, `-r / k` up, is past `tall`: its own height is charged for its rounding.)
            let loose = |h: f64| rough + loose + (long + gamma(64)) * (tall + radius + h.abs());
            limits_of(axes, *kind, *u, *v, |w, h| {
                out.push(Limit {
                    w,
                    o,
                    h,
                    loose: loose(h) * (1.0 + gamma(16)),
                });
            });
        }
        Some(out)
    }

    /// What stands within `off` of the pair's own curve `own` ends where the clip ends `shape`, the one stored
    /// for it: as `own` and the extents' sides ([`Limit`]) range over all they are known to, and each side by `off`
    /// either way besides, every crossing stays within `within` less `off` of the place of `own` at the parameter
    /// the clip cuts `shape` at, none comes or goes, and no two, of one side or of several, meet, so the
    /// sides end the two in the same order. The most a crossing is from its cut, plus `off`; `None` where any of
    /// this fails, at a crossing outside the extents too. The sides `skip` takes are the caller's own to prove,
    /// and it adds [`Own::stray`].
    pub(in crate::analytic) fn holds(
        &self,
        shape: &Shape,
        own: &Own,
        [off, within]: [f64; 2],
        skip: impl Fn(&Limit) -> bool,
    ) -> Option<f64> {
        let around = matches!(own.course, Course::Conic { .. });
        let (mut most, mut swept) = (off, Vec::new());
        for limit in self.limits(own.rough)?.iter().filter(|l| !skip(l)) {
            let mut cuts = Vec::new();
            shape.crossings(&limit.side(), &mut cuts);
            let by = off * norm3_upper([limit.w.x, limit.w.y, limit.w.z]);
            let by = Ivl::checked(-by, by);
            let runs = match &own.course {
                Course::Line { o, d, reach } => {
                    along(limit.at(own.base, o) + by, dot(limit.w, d), *reach, &cuts)?
                }
                Course::Conic { c, a, b } => round(
                    limit.at(own.base, c) + by,
                    [dot(limit.w, a), dot(limit.w, b)],
                    &cuts,
                )?,
            };
            for (cut, [low, high]) in runs {
                let speed = match &own.course {
                    Course::Line { d, .. } => length(d).hi,
                    Course::Conic { a, b, .. } => {
                        let (s, c) = Trig::sin_cos(Ivl::new(low, high));
                        length(&sum(&times(b, c), &times(a, Ivl::from(0.0) - s))).hi
                    }
                };
                let far = (high - cut).max(cut - low);
                let moved = (off + speed * far) * (1.0 + gamma(8));
                if !moved.is_finite() {
                    return None;
                }
                most = most.max(moved);
                let pad = 8.0 * f64::EPSILON * low.abs().max(high.abs()).max(TAU);
                let from = low - pad;
                let from = if around { from.rem_euclid(TAU) } else { from };
                swept.push([from, high - low + 4.0 * pad]);
            }
        }
        (ordered(swept, around) && most <= within).then_some(most)
    }
}

/// Whether no two of the sweeps meet, on a whole turn where `around`.
fn ordered(mut swept: Vec<Sweep>, around: bool) -> bool {
    swept.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let next = swept.iter().skip(1).map(|s| s[0]);
    let last = swept
        .first()
        .map(|s| if around { s[0] + TAU } else { f64::INFINITY });
    swept
        .iter()
        .zip(next.chain(last))
        .all(|([low, by], next)| low + by < next)
}

/// Each cut of a line, whose side has the value `value` at its start and `slope` along it, with the
/// parameters between which its crossing is. None where the side keeps its sign over the whole reach and
/// the cut is past it; `None` where neither is so.
fn along(value: Ivl, slope: Ivl, reach: f64, cuts: &[f64]) -> Option<Vec<(f64, Sweep)>> {
    if (value + slope * Ivl::new(-reach, reach)).mig() > 0.0 {
        return cuts.iter().all(|t| t.abs() > reach).then(Vec::new);
    }
    let &[cut] = cuts else {
        return None;
    };
    if slope.mig() == 0.0 {
        return None;
    }
    let at = (Ivl::from(0.0) - value) / slope;
    at.is_finite()
        .then(|| vec![(cut, [at.lo.min(cut), at.hi.max(cut)])])
}

/// Each cut of a conic, whose side has the value `value` at its centre and `al` and `be` along its axes,
/// with the parameters between which its crossing is, one and no more.
///
/// The parameters are guessed in doubles from the ends of `value` and proved by the signs there:
/// `value + al cos t + be sin t` has two zeros in a turn at the most, so where it turns its sign over
/// each of two stretches apart it has one in each and no other. (The caller finds the stretches apart.)
fn round(value: Ivl, [al, be]: [Ivl; 2], cuts: &[f64]) -> Option<Vec<(f64, Sweep)>> {
    if cuts.is_empty() {
        return (value.square().lo > (al.square() + be.square()).hi).then(Vec::new);
    }
    let &[_, _] = cuts else {
        return None;
    };
    let wide = |x: Ivl| x.hi - x.lo;
    // A little past the ends, for the guess's own rounding.
    let past =
        1e-6 * wide(value) + wide(al) + wide(be) + gamma(64) * (al.mag() + be.mag() + value.mag());
    let (phi, r) = (
        fmath::atan2(be.mid(), al.mid()),
        fmath::hypot(al.mid(), be.mid()),
    );
    let offs = [value.lo - past, value.hi + past].map(|v| fmath::acos(-v / r));
    let at = |t: f64| {
        let (s, c) = Trig::sin_cos(Ivl::from(t));
        value + al * c + be * s
    };
    let mut runs = Vec::with_capacity(2);
    for (&cut, sign) in cuts.iter().zip([-1.0, 1.0]) {
        // (Past a touch the arc cosine is not a number, and so is no bound.)
        let [one, other] = offs.map(|off| cut + wrap_angle(phi + sign * off - cut));
        if !(one.is_finite() && other.is_finite()) {
            return None;
        }
        let pad = 64.0 * f64::EPSILON * TAU;
        let (low, high) = (one.min(other).min(cut) - pad, one.max(other).max(cut) + pad);
        let (from, to) = (at(low), at(high));
        let turns = (from.hi < 0.0 && to.lo > 0.0) || (from.lo > 0.0 && to.hi < 0.0);
        if !turns || high - low > 3.0 {
            return None;
        }
        runs.push((cut, [low, high]));
    }
    Some(runs)
}
