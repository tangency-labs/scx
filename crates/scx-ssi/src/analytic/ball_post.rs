// Written for solidcorex. Apache-2.0.
//! A ball and a post that nearly touches inside it (row PF10296, issue #800), or that a pole of the
//! ball lies on (issue #3734, below). For the first: the post's axis
//! stands `R - r + g` from the ball's centre, `g` no more than two tolerances and not zero. The
//! pair that touches ([`super::nodal`]) is asked first; past two tolerances the general method
//! proves the walls apart beside the touch, and within them it halves there without end, or not, by
//! where a seam happens to cut the walls. Nothing here reads a seam.
//!
//! **The section.** Let `d = R - r + g` be the axis's distance from the centre, and `N` the point
//! of the post's wall farthest from the centre, level with it. From `N` take `x` towards the
//! centre, `z` along the axis and `y` square to both. The post is `x^2 + y^2 = 2 r x`, and on it the
//! ball's equation is
//!
//! `D = z^2 - k (x^2 + y^2) - F = 0`, `k = d / r`, `F = R^2 - (d + r)^2 = -g (R + d + r)`:
//!
//! on the post `k (x^2 + y^2) = 2 d x`. So `D` is a quadratic form about `N` less a constant, and
//! nothing cancels near the touch. `F` is read from the exact product [`nodal::off_the_class`].
//!
//! **The branches.** With the post's angle `2 h` from `N`, `x = 2 r sin^2 h`, `y = 2 r sin h cos h`,
//! and `K = 4 d r`,
//!
//! - `F > 0` (the post inside the touch): `z = +-sqrt(F + K sin^2 h)`, a loop round the post
//!   on each side, `2 sqrt F` apart at `N`;
//! - `F < 0` (the post through the ball's wall): one loop. With `q = -F / K` and `sin^2 h = q +
//!   (1 - q) sin^2 w`, `cos h = sqrt(1 - q) cos w` and `z = sqrt(K + F) sin w`, one turn of `w`
//!   is the whole of it, and it passes `N` on both sides, `2 sqrt(-F / k)` from it to either.
//!
//! **A pole of the ball on the post's wall** (issue #3734): a ball centred on the wall, its axis
//! along the post's, for one. The section then runs through the ball's poles, where the ball's own
//! angle turns at once and the general method finds a curve of thousands of points, or none that it
//! can prove. The same two branches are the section of any ball and post whose walls cross openly,
//! with `d` the axis's distance as it is and `F = R^2 - (d + r)^2` far from zero, and nothing in
//! them reads the ball's axis: so they are taken there too. The ball's own coordinates are read
//! only where the pieces are cut at its seam and poles, as everywhere.
//!
//! **Fitted and proved** as two crossing cylinders' section is ([`super::crossing`]), with this `D`:
//! its second derivative is at most twice the greater of 1 and `k`.
//!
//! **A seam of the ball** is a great circle of it, and one that passes the node comes within the
//! tolerance of the post there, in one touch as an intersector reads it. The section still crosses
//! it, on both sides of the node, so it is cut at those two places ([`seam_crossings`]).

use core::f64::consts::PI;

use scx_curve::{Circle, bounded_radius_tol};
use scx_num::binomial::bernstein_product;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cylinder, Sphere};

use super::Intersection;
use super::clip::Clip;
use super::coaxial::{Form, Revolution};
use super::crossing::{
    Cubic, FIRST, Level, Place, ROUND, Run, SHARE, clipped, follows, hermite, norm, written,
};
use super::nodal::off_the_class;

/// The deepest halving of a quarter turn.
const DEPTH: u32 = 52;

/// The most cubics of one loop, of which a section has two at most: only a stop for halvings that
/// do not end.
const MOST: usize = 1 << 15;

/// The share of the ball's radius the walls of a pair whose section passes a pole stand from
/// touching at least, on either side of the post.
const OPEN: f64 = 0.1;

/// Whether the branches of a pair of `level` `F` and ratio `k` turn at the node no tighter than the
/// curve check lets a curve of the ball's size turn ([`bounded_radius_tol`]), twice over: their
/// radius there is `sqrt F / k` for two loops and `sqrt(-F k)` for one. A pair stored a rounding off
/// touching turns tighter where the ball is large and far out: its section is true and would not
/// pass the check, and the pair is left to be refused.
fn turns_openly(level: f64, k: f64, big: f64) -> bool {
    let radius = if level > 0.0 {
        level.sqrt() / k
    } else {
        (-level * k).sqrt()
    };
    // The loop's length is some four radii of the ball, and its parameter runs as its length.
    let round = 4.0 * big;
    radius > 2.0 * bounded_radius_tol(round, round)
}

/// The pair in the axes of the module docs.
struct Pair {
    node: Point3,
    /// The unit directions of `x`, `y` and `z`.
    axes: [Vec3; 3],
    r: f64,
    /// `d / r`.
    k: f64,
    /// `F`.
    level: f64,
    /// How far a point's place in space may be off by rounding.
    rounding: f64,
}

impl Pair {
    /// The pair where the post's wall passes the ball's within two tolerances of touching it from
    /// inside, and does not touch it, or passes a pole of the ball ([`Self::through_a_pole`]);
    /// `None` for any other.
    fn of([ra, rb]: [&Revolution; 2], tol: f64) -> Option<Self> {
        let (s, big, c, r) = match (ra.form, rb.form) {
            (Form::Sphere { r: big }, Form::Cylinder { r }) => (ra, big, rb, r),
            (Form::Cylinder { r }, Form::Sphere { r: big }) => (rb, big, ra, r),
            _ => return None,
        };
        if let Some(pair) = Self::through_a_pole(s, big, c, r, tol) {
            return Some(pair);
        }
        let inner = big - r;
        if inner <= 0.0 {
            return None;
        }
        // Most pairs stand far off the class, so it is asked in plain arithmetic first.
        let [x, y, h] = c.axes.local(s.axes.o);
        let rough = fmath::hypot(x, y);
        if (rough - inner).abs() > 2.0 * tol || rough <= 0.0 {
            return None;
        }
        let (off, zz) = off_the_class(s, big, c, r);
        // `d^2 - (R - r)^2`, and `g` from it.
        let off = off.quotient(&zz);
        let d = (inner * inner + off).max(0.0).sqrt();
        let g = off / (d + inner);
        if g == 0.0 || g.abs() > 2.0 * tol || d <= 0.0 {
            return None;
        }
        let towards = (c.axes.x * x + c.axes.y * y) / rough;
        let foot = c.axes.o + c.axes.z * h;
        let node = foot - towards * r;
        let far = [node, c.axes.o, s.axes.o]
            .iter()
            .map(|p| p.to_vec().length())
            .sum::<f64>()
            + ra.reach
            + rb.reach;
        Some(Self {
            node,
            axes: [towards, c.axes.z.cross(towards), c.axes.z],
            r,
            k: d / r,
            level: -g * (big + d + r),
            // The direction to the axis is read over their distance.
            rounding: ROUND * far * (1.0 + big / d),
        })
    }

    /// The pair where a pole of the ball lies within two tolerances of the post's wall and the
    /// walls cross openly ([`OPEN`]), whichever way the ball's axis leans; `None` for any other.
    // perf: replaces the general method's trace through the pole, or its refusal.
    fn through_a_pole(s: &Revolution, big: f64, c: &Revolution, r: f64, tol: f64) -> Option<Self> {
        let on_wall = [big, -big].iter().any(|h| {
            let [x, y, _] = c.axes.local(s.axes.o + s.axes.z * *h);
            (fmath::hypot(x, y) - r).abs() <= 2.0 * tol
        });
        if !on_wall {
            return None;
        }
        let [x, y, h] = c.axes.local(s.axes.o);
        let d = fmath::hypot(x, y);
        // From touching at the near side of the wall, outside or inside, and at the far side.
        let near = big - (d - r).abs();
        let across = big - (d + r);
        if d <= tol || near <= OPEN * big || across.abs() <= OPEN * big {
            return None;
        }
        let towards = (c.axes.x * x + c.axes.y * y) / d;
        let foot = c.axes.o + c.axes.z * h;
        let node = foot - towards * r;
        let far = [node, c.axes.o, s.axes.o]
            .iter()
            .map(|p| p.to_vec().length())
            .sum::<f64>()
            + s.reach
            + c.reach;
        Some(Self {
            node,
            axes: [towards, c.axes.z.cross(towards), c.axes.z],
            r,
            k: d / r,
            level: across * (big + d + r),
            rounding: ROUND * far * (1.0 + big / d),
        })
    }

    /// How far apart the branches pass each other at the node.
    fn neck(&self) -> f64 {
        2.0 * if self.level > 0.0 {
            self.level.sqrt()
        } else {
            (-self.level / self.k).sqrt()
        }
    }

    /// `K` of the module docs.
    fn most(&self) -> f64 {
        4.0 * self.k * self.r * self.r
    }

    /// The point at `t`, `h` on the side `sign` of a pair of loops or `w` of the one, with its
    /// tangent `(x - r, y, 0) x (-k x, -k y, z)`, which runs with `t` where `sign` is positive.
    fn at(&self, sign: f64, t: f64) -> Option<Place> {
        let (sin, cos) = fmath::sin_cos(t);
        let (s, c, z) = if self.level > 0.0 {
            let z = (self.level + self.most() * sin * sin).sqrt();
            (sin, cos, sign * z)
        } else {
            let q = -self.level / self.most();
            let s = (q + (1.0 - q) * sin * sin).sqrt();
            let z = (self.most() + self.level).sqrt() * sin;
            (s, (1.0 - q).sqrt() * cos, z)
        };
        let (x, y) = (2.0 * self.r * s * s, 2.0 * self.r * s * c);
        let d = [y * z, (self.r - x) * z, self.k * self.r * y];
        let l = norm(d);
        (l > 0.0 && l.is_finite()).then(|| Place {
            p: [x, y, z],
            d: d.map(|v| v * sign / l),
        })
    }

    /// How far the cubic `q` may stand from the section of the two walls as given.
    fn proved(&self, q: &[[f64; 3]; 4]) -> Option<f64> {
        let [x, y, z] = [0, 1, 2].map(|i: usize| q.map(|p| p.get(i).copied().unwrap_or(f64::NAN)));
        let largest = |v: &[f64]| v.iter().fold(0.0, |m: f64, x| m.max(x.abs()));
        let round: Vec<f64> = bernstein_product(&x, &x)
            .iter()
            .zip(&bernstein_product(&y, &y))
            .map(|(a, b)| a + b)
            .collect();
        let up = bernstein_product(&z, &z);
        let raised = bernstein_product(&x, &[1.0; 4]);
        let (wide, tall) = (largest(&round), largest(&up));
        let off = round
            .iter()
            .zip(&raised)
            .map(|(a, x)| (a - 2.0 * self.r * x).abs())
            .fold(0.0, f64::max)
            + ROUND * (wide + 2.0 * self.r * largest(&x));
        let level = up
            .iter()
            .zip(&round)
            .map(|(z, a)| (z - self.k * a - self.level).abs())
            .fold(0.0, f64::max)
            + ROUND * (tall + self.k * wide + self.level.abs());
        let slope = q.map(|[x, y, z]| [-self.k * x, -self.k * y, z]);
        let near = Level {
            off: off / self.r,
            most: level,
            slope: &slope,
            blur: ROUND * slope.iter().map(|v| norm(*v)).fold(0.0, f64::max),
            bend: self.k.max(1.0),
            r: self.r,
        }
        .reach(q, [self.r, 0.0])?;
        let placed = self.rounding + ROUND * q.iter().map(|p| norm(*p)).fold(0.0, f64::max);
        Some(near + placed)
    }

    /// The point `l` of the pair's axes in space.
    fn space(&self, [x, y, z]: [f64; 3]) -> [f64; 3] {
        let [ex, ey, ez] = self.axes;
        let p = self.node + ex * x + ey * y + ez * z;
        [p.x, p.y, p.z]
    }

    /// The cubics from `t0` to `t1`, halved until each is proved within `goal`, onto `out`.
    fn fit(
        &self,
        sign: f64,
        (t0, from): (f64, Place),
        (t1, to): (f64, Place),
        goal: f64,
        depth: u32,
        out: &mut Vec<Cubic>,
    ) -> Option<()> {
        if depth >= DEPTH || out.len() >= MOST {
            return None;
        }
        let size = 2.0 * (self.most() + self.level.max(0.0)).sqrt() + 4.0 * self.r;
        if let Some((q, length)) = hermite(&from, &to)
            && let Some(off) = self.proved(&q)
            && off <= goal
            && follows(&from, &to, length, size, goal)
        {
            out.push(Cubic {
                p: q.iter().map(|p| self.space(*p)).collect(),
                ends: [from, to],
                length,
            });
            return Some(());
        }
        let tm = 0.5 * (t0 + t1);
        let mid = (tm, self.at(sign, tm)?);
        self.fit(sign, (t0, from), mid, goal, depth + 1, out)?;
        self.fit(sign, mid, (t1, to), goal, depth + 1, out)
    }

    /// The section's loops, each proved within `goal`, from the side away from the node.
    fn loops(&self, goal: f64) -> Option<Vec<Run>> {
        // A loop of a pair is half a turn of `h`, the one loop a whole turn of `w`.
        let (signs, quarters): (&[f64], u32) = if self.level > 0.0 {
            (&[1.0, -1.0], 2)
        } else {
            (&[1.0], 4)
        };
        signs
            .iter()
            .map(|&sign| {
                let angle = |i: u32| 0.5 * PI * f64::from(1 + i);
                let start = self.at(sign, angle(0))?;
                let (mut from, mut cubics) = (start, Vec::new());
                for i in 1..=quarters {
                    // The last quarter ends on the start as it was read.
                    let to = if i == quarters {
                        start
                    } else {
                        self.at(sign, angle(i))?
                    };
                    let ends = [(angle(i - 1), from), (angle(i), to)];
                    self.fit(sign, ends[0], ends[1], goal, 0, &mut cubics)?;
                    from = to;
                }
                Some(Run {
                    cubics,
                    closed: true,
                })
            })
            .collect()
    }
}

/// The section of the pair inside both extents, oriented along `n_a x n_b`; `None` for a pair that
/// is not one of these, and for branches that pass within the tolerance of each other or turn too
/// tightly there ([`turns_openly`]); `General`
/// where a cubic is not proved or a side of an extent grazes the curve.
// perf: replaces the general method's trace of such a pair, or its refusal.
pub(super) fn section(
    on: [&Revolution; 2],
    clip: &Clip<'_>,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let pair = Pair::of(on, tol)?;
    let neck = pair.neck();
    let big = pair.r * (1.0 + pair.k);
    if neck.is_nan() || neck <= tol || !turns_openly(pair.level, pair.k, big) {
        return None;
    }
    Some(pieces(&pair, clip, SHARE * tol.min(neck), tol).map_or(Closed::General, Closed::Solved))
}

/// [`section`]'s curves, each stated within `goal`.
fn pieces(pair: &Pair, clip: &Clip<'_>, goal: f64, tol: f64) -> Option<Intersection> {
    let sides = clip.sides();
    let mut curves = Vec::new();
    for run in pair.loops(FIRST * goal)? {
        // The lone places are left out, as the pieces no longer than the tolerance are below.
        let (parts, _) = clipped(&run, clip, &sides, tol)?;
        for mut kept in parts {
            kept.joined(goal, |q| pair.proved(q), |p| pair.space(p))?;
            let length = kept.length();
            if length > tol {
                curves.push(written(&kept, clip, goal, 0.5 * length)?);
            }
        }
    }
    Some(Intersection::pieces(curves, Vec::new()))
}

/// The share of the reach a crossing handed back may stand from its root.
const PLACED: f64 = 0.5;

/// Where the arc `interval` of the circle `c` on `ball` crosses the wall of `post` on either side
/// of its touch at `at`, as parameters inside the interval, for a pair whose section is the one of
/// this module; `None` for any other, and where the touch stands.
///
/// **Proved.** The square of the distance to the post's axis less `r^2` is a trigonometric
/// polynomial of degree two in the circle's angle. Its second derivative is enclosed off zero over
/// the stretch handed back, so it has two roots there at most, and it changes sign within
/// [`PLACED`] of `reach` of each place, read at parameters that are no farther from it as stored
/// ([`beside`]), and the places stand farther apart than `reach`. An arc whose parameters are too
/// large to hold such a neighbour has no answer.
// perf: once per touch of a ball's own circle on a post: arithmetic alone.
#[must_use]
pub fn seam_crossings(
    (ball, post): (&Sphere, &Cylinder),
    c: &Circle,
    interval: Extent1d,
    at: f64,
    reach: f64,
) -> Option<[f64; 2]> {
    let (big, r) = (ball.radius().mm(), post.radius().mm());
    let (o, z) = (post.frame().origin(), post.frame().z().as_vec());
    let flat = |v: Vec3| v - z * v.dot(z);
    let off = flat(ball.frame().origin() - o).length() - (big - r);
    if big <= r || off == 0.0 || off.abs() > 2.0 * reach {
        return None;
    }
    let d = big - r + off;
    if !turns_openly(-off * (big + d + r), d / r, big) {
        return None;
    }
    let wide = c.radius().mm();
    let sign = c.sense().sign();
    let w = flat(c.frame().origin() - o);
    let x = flat(c.frame().x().as_vec()) * wide;
    let y = flat(c.frame().y().as_vec()) * (wide * sign);
    // `f = a + b cos + d sin + e cos 2 + g sin 2`, and the rounding of its value: some ten
    // products no larger than `size^2`, and the places' own coordinates.
    let size = w.length() + wide + r;
    let far = (c.frame().origin() - o).length() + (o - Point3::ORIGIN).length();
    let slack = 8.0 * f64::EPSILON * size * (size + far);
    let a = (w.dot(w) - r * r) + 0.5 * (x.dot(x) + y.dot(y));
    let (b, d) = (2.0 * w.dot(x), 2.0 * w.dot(y));
    let (e, g) = (0.5 * (x.dot(x) - y.dot(y)), x.dot(y));
    let value = |t: f64| {
        let ((s1, c1), (s2, c2)) = (fmath::sin_cos(t), fmath::sin_cos(2.0 * t));
        a + b * c1 + d * s1 + e * c2 + g * s2
    };
    let slope = |t: f64| {
        let ((s1, c1), (s2, c2)) = (fmath::sin_cos(t), fmath::sin_cos(2.0 * t));
        d * c1 - b * s1 + 2.0 * (g * c2 - e * s2)
    };
    let bend = |t: f64| {
        let ((s1, c1), (s2, c2)) = (fmath::sin_cos(t), fmath::sin_cos(2.0 * t));
        -(b * c1 + d * s1) - 4.0 * (e * c2 + g * s2)
    };
    // The deepest place, then the root on each side of it.
    let mut mid = at;
    for _ in 0..8 {
        mid -= slope(mid) / bend(mid);
    }
    let half = (-2.0 * value(mid) / bend(mid)).sqrt();
    if !(half > 0.0 && half < 0.5) || (mid - at).abs() >= half {
        return None;
    }
    let ts = [-half, half].map(|h| {
        let mut t = mid + h;
        for _ in 0..8 {
            t -= value(t) / slope(t);
        }
        t
    });
    let [t0, t1] = ts;
    let within = PLACED * reach / wide;
    let inside =
        interval.min() + within < t0 && t1 + within < interval.max() && t0 < mid && mid < t1;
    if !inside || (t1 - t0) * wide * fmath::cos(0.5 * (t1 - t0)) <= reach {
        return None;
    }
    let [out0, in0] = [-within, within].map(|by| beside(t0, by));
    let [in1, out1] = [-within, within].map(|by| beside(t1, by));
    let (out0, in0, in1, out1) = (out0?, in0?, in1?, out1?);
    // Over the stretch the second derivative moves by no more than the third's bound allows, from
    // where it is read: the middle as stored, the ends as they are taken.
    let third = b.abs() + d.abs() + 8.0 * (e.abs() + g.abs());
    let middle = 0.5 * (t0 + t1);
    let run = (middle - out0).max(out1 - middle) * (1.0 + 4.0 * f64::EPSILON);
    let turn = bend(middle);
    let bent = Ivl::new(turn - third * run - slack, turn + third * run + slack);
    if bent.lo <= 0.0 && bent.hi >= 0.0 {
        return None;
    }
    let side = turn.signum();
    let changes = |out: f64, inner: f64| side * value(out) > slack && side * value(inner) < -slack;
    (changes(out0, in0) && changes(out1, in1)).then_some(ts)
}

/// The parameter `by` from `t`, or its neighbour next to `t` where it is stored farther than that
/// (the difference of two parameters this near is exact); `None` where that neighbour is `t`.
fn beside(t: f64, by: f64) -> Option<f64> {
    let mut to = t + by;
    if (to - t).abs() > by.abs() {
        to = if by > 0.0 {
            to.next_down()
        } else {
            to.next_up()
        };
    }
    (to != t && (to - t).abs() <= by.abs()).then_some(to)
}

#[cfg(test)]
mod tests;
