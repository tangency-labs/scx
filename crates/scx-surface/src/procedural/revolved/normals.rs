// Written for solidcorex. Apache-2.0.
//! How far the normals of a net read as a revolution stand from the revolution's own (row
//! PF5101).
//!
//! The reading ([`one_circle`](super::one_circle), `NurbsRevolution::of`) holds positions: each
//! control point within a slack of its place. A normal is made of derivatives, and those turn by
//! a displacement over the length of the span it is on: 5e-11 on a span 1e-6 long turns the
//! tangent by 5e-5 rad, and an offset by 0.5 along that normal moves by 2.5e-5. So an offset
//! made from the reading owes, beside the slack, its distance times the bound here, taken from
//! what the points and weights really are, span by span.
//!
//! **Round the axis.** On a rational quadratic span with points `p_i` and normalised middle
//! weight `w`, the derivative runs along
//! `q = w (1-s)^2 (p1-p0) + s(1-s) (p2-p0) + w s^2 (p2-p1)`. The arc of the circle through the
//! ends' directions has the same with its own legs and `cos`, the cosine of its half sweep, and
//! there `|q| >= c cos / 2`, `c` the chord (its part along the chord). The three factors sum to
//! at most one, so the two directions differ by at most
//! `(|w - cos| max|leg| + max|leg - its own|) / (c cos / 2)`. At one parameter along the
//! meridian the legs are convex combinations of the columns', and so is the radius that scales
//! the arc's: the bound of a whole net is the largest of its columns'.
//!
//! **Along the meridian.** The net less the revolution is a net of the points' displacements
//! `e`, whose derivative on a knot span is at most `4 p e W / (w dk)` (`W`, `w` the largest and
//! least weights, `dk` the shortest support: about the curve's own point there every `e` is
//! at most `2e`, and two neighbours, weighted, differ by twice that), over the least `|g'|`
//! there, enclosed.
//!
//! With the two tangents off by `a` and `b` of the revolution's own lengths (which are square
//! to each other), their cross product is off by at most `a + b + ab` of its length: the sine
//! of the normals' angle at most, and the unit normals differ by at most `√2` times that.
//!
//! **A pole** is a column that is one point, the same numbers in every row of the Cartesian
//! net. It adds nothing to the legs at any parameter, so the largest of the other columns'
//! bounds holds up to the pole, the limit included. Points apart by a rounding are no pole:
//! the parallels shrink to nothing beside them and the rounding does not, so near enough to
//! them the normal is anything. The turn there is that rounding over the column's own radius,
//! and the net is declined.
//!
//! **What the bound is held against** is the surface of the points and weights, `(P, w)`, as
//! the general offset's factor of a pole reads it
//! ([`PoleFactor`](scx_nurbs_surface::PoleFactor), row PF2382): there a pole of one point is
//! exact, and its normal is the parallels' limit. The net also stores the products `fl(P w)`,
//! which round (exact ones need up to 106 bits) and are evaluated. They move a point by at
//! most half an ulp of its coordinates, inside [`ROUNDING`], which is charged. But a normal
//! *evaluated* from them beside a pole leans by that rounding over the parallel's radius, as
//! `1 / v`: of an offset by 0.5 from a pole 3 along the axis, 8e-14 at `v = 1e-3` and 8e-6 at
//! `1e-11`. That lean is not in the bound here, nor in the general offset's.
//!
//! A net given as products (`NurbsSurface::from_homogeneous`) is held against the same
//! `(P, w)`, its points `P = fl(fl(P w) / w)` being the rounded side there: at most half an ulp
//! from the quotient, inside [`ROUNDING`] too. One point in every row may come back as two, a
//! rounding apart, where the weights differ (7 with weights 1 and `√½`). That is no pole.
//!
//! **Weights** apart from the reference column's times one factor, by `r` at most, move a leg
//! by `6 r` times the columns' distances from one point, weighted as the columns are. Taken from
//! a pole those fall with the parallel. With two poles the point is the nearer one, and what the
//! other one weighs is at most `W / (w p)` of its neighbour's weight there (one Bezier span;
//! with a knot between them the two never weigh together).

use scx_num::fmath::hypot;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::super::FRAC_1_SQRT_2;
use super::super::dual::D1;
use super::{Meridian, NurbsRevolution, PositiveCheck};

/// A few roundings of a point's coordinates, or of a weight.
pub(super) const ROUNDING: f64 = 4.0 * f64::EPSILON;

/// How often a knot span of the meridian is halved for its least speed, at most: down to the
/// pieces the regularity check may cut it to ([`MAX_PIECES`](super::MAX_PIECES)). A waisted
/// spindle's degree-7 span takes more than 8.
const HALVINGS: u32 = super::MAX_PIECES.ilog2();

/// A span of the turn: the arc it is held against, about the circle's centre.
struct Arc {
    /// The arc's points: its ends, and where its tangents there meet.
    at: [Vec3; 3],
    /// Its legs: first, chord, last.
    legs: [Vec3; 3],
    /// The least length of its derivative's direction `q`.
    least: f64,
    /// Its middle weight, `cos` of half its sweep.
    cos: f64,
    /// How far the span's normalised middle weight is from `cos`.
    weight: f64,
}

/// The legs of three points: first, chord, last.
fn legs([p0, p1, p2]: [Vec3; 3]) -> [Vec3; 3] {
    [p1 - p0, p2 - p0, p2 - p1]
}

fn longest(vs: &[Vec3]) -> f64 {
    vs.iter().map(|v| v.length()).fold(0.0, f64::max)
}

impl Arc {
    /// The arc of the circle of `radius` in the plane across `z` between the directions of the
    /// span's ends (`r` its points less the centre, `w` their weights).
    fn of([r0, _, r2]: [Vec3; 3], [w0, w1, w2]: [f64; 3], z: Vec3, radius: f64) -> Option<Self> {
        let rim = |r: Vec3| Some((r - z * r.dot(z)).normalized()?.as_vec() * radius);
        let (a0, a2) = (rim(r0)?, rim(r2)?);
        let mid = (a0 + a2) * 0.5;
        let m2 = mid.length_squared();
        if !m2.positive() {
            return None;
        }
        let at = [a0, mid * (radius * radius / m2), a2];
        let cos = mid.length() / radius;
        let least = 0.5 * (a2 - a0).length() * cos;
        least.positive().then(|| Self {
            at,
            legs: legs(at),
            least,
            cos,
            weight: (w1 / (w0 * w2).sqrt() - cos).abs(),
        })
    }

    /// The angle's bound for a column of this span: `points` the column's, its radius `scale`
    /// times the circle's, `weights` how far its weights are from the reference column's times
    /// one factor (relative), `reach` the length those can move a point by, `size` that of the
    /// coordinates the points were read from.
    fn off(&self, points: [Vec3; 3], scale: f64, (weights, reach): (f64, f64), size: f64) -> f64 {
        let own = legs(points);
        let moved = own
            .iter()
            .zip(&self.legs)
            .map(|(l, a)| (*l - *a * scale).length())
            .fold(0.0, f64::max);
        let weight = self.weight + (2.0 * self.cos + ROUNDING) * weights;
        // two points of a leg, each moved by up to three times the weights' difference
        let shifted = 6.0 * weights * reach;
        (weight * longest(&own) + moved + shifted + ROUNDING * size) / (scale * self.least)
    }

    /// How far the span's points stand from the arc's at one parameter, over the radius: its
    /// points' displacement, and a middle weight's (at most its relative change times a leg).
    fn apart(&self, points: [Vec3; 3], radius: f64) -> f64 {
        let moved = points
            .iter()
            .zip(&self.at)
            .map(|(p, a)| (*p - *a).length())
            .fold(0.0, f64::max);
        (moved + self.weight / self.cos * longest(&legs(points))) / radius
    }
}

/// A unit normal's error where the tangents are off by `a` and `b` of their lengths (module docs);
/// `None` where that leaves it open.
fn normal_off(a: f64, b: f64) -> Option<f64> {
    let sine = a + b + a * b;
    (sine < 1.0).then_some(sine * 2.0 * FRAC_1_SQRT_2)
}

/// How far a net, or a chain of arcs, is from what it was read as, at one parameter.
#[derive(Clone, Copy, Debug)]
pub(super) struct Off {
    /// Its unit normal.
    pub(super) turned: f64,
    /// Its points, in mm.
    pub(super) moved: f64,
}

impl Off {
    /// How far its offset by `d` is from the offset of what it was read as.
    pub(super) fn at(self, d: f64) -> f64 {
        self.moved + d.abs() * self.turned
    }
}

/// How far the unit normal, in its plane, of a chain of arcs read as one circle (`pts`, `ws`,
/// the circle's `centre`, `z` and `radius` as [`one_circle`](super::one_circle) gives them)
/// stands from the point's own radius over `radius`, and its points from the circle's, at any
/// parameter; `None` where no bound is found.
pub(super) fn circle_off(
    pts: &[Point3],
    ws: &[f64],
    (centre, z, radius): (Point3, Vec3, f64),
    size: f64,
) -> Option<Off> {
    let (mut turned, mut apart) = (0.0_f64, 0.0_f64);
    for (p, w) in pts.windows(3).step_by(2).zip(ws.windows(3).step_by(2)) {
        let (&[p0, p1, p2], &[w0, w1, w2]) = (p, w) else {
            return None;
        };
        let r = [p0 - centre, p1 - centre, p2 - centre];
        let arc = Arc::of(r, [w0, w1, w2], z, radius)?;
        turned = turned.max(arc.off(r, 1.0, (0.0, 0.0), size + radius));
        apart = apart.max(arc.apart(r, radius));
    }
    Some(Off {
        turned: normal_off(turned, 0.0)? + apart,
        moved: apart * radius + ROUNDING * (size + radius),
    })
}

impl NurbsRevolution {
    /// How far the unit normal of the net `n` this was read from stands from the one its offset
    /// moves along (the meridian's normal, carried round by the reference column), and its
    /// points from the revolution's, at any parameter (module docs); `None` where no bound is
    /// found.
    ///
    /// perf: one more pass over the net, and a few enclosures of the meridian's derivative a
    /// knot span, before anything is fitted.
    pub(super) fn normals_off(&self, n: &NurbsSurface<3>, meridian: &Meridian<'_>) -> Option<Off> {
        let (pts, weights) = (n.points(), n.weights()?);
        let (rows, cols) = (pts.nrows(), pts.ncols());
        let at = |i: usize, j: usize| Some(Point3::from_array(*pts.get(i, j)?) - self.centre);
        let wt = |i: usize, j: usize| weights.get(i, j).copied();
        let size = self.centre.to_vec().length()
            + self.radius
            + (0..rows)
                .flat_map(|i| (0..cols).filter_map(move |j| Some(at(i, j)?.length())))
                .fold(0.0, f64::max);
        let near = ROUNDING * size;

        let mut arcs = Vec::with_capacity(rows / 2);
        let mut apart = 0.0_f64;
        for (r, c) in self
            .rows
            .windows(3)
            .step_by(2)
            .zip(self.ratios.windows(3).step_by(2))
        {
            let (&[r0, r1, r2], &[c0, c1, c2]) = (r, c) else {
                return None;
            };
            let arc = Arc::of([r0, r1, r2], [c0, c1, c2], self.z, self.radius)?;
            apart = apart.max(arc.apart([r0, r1, r2], self.radius));
            arcs.push(arc);
        }

        // Each column's point in the first row, its weight there, whether it is a pole, and its
        // radius over the reference column's.
        let mut columns = Vec::with_capacity(cols);
        let mut ratio = 0.0_f64;
        for j in 0..cols {
            let (g, w0) = (at(0, j)?, wt(0, j)?);
            let mut pole = true;
            for (i, c) in self.ratios.iter().enumerate() {
                // the net's own numbers: less the centre, two a rounding apart may be one
                pole &= pts.get(i, j)? == pts.get(0, j)?;
                ratio = ratio.max((wt(i, j)? / (c * w0) - 1.0).abs());
            }
            let scale = if pole {
                0.0
            } else {
                g.dot(self.x) / self.radius
            };
            columns.push((g, w0, pole, scale));
        }
        let poles: Vec<Vec3> = columns.iter().filter(|c| c.2).map(|c| c.0).collect();
        // The distance the weights' differences are read over: from the poles, or any point.
        let bases = if poles.is_empty() {
            vec![columns.first()?.0]
        } else {
            poles
        };
        let knots = n.knot_vector(ParamAxis::V);
        let p = knots.degree();
        let degree = f64::from(u32::try_from(p).ok()?);
        let (least, most) = columns.iter().fold((f64::INFINITY, 0.0_f64), |(a, b), c| {
            (a.min(c.1), b.max(c.1))
        });
        // What the pole away from the parameter weighs, over its neighbour's weight there.
        let across = bases
            .first()
            .zip(bases.last())
            .map_or(0.0, |(a, b)| (*a - *b).length())
            * (most / (least * degree));

        let (mut round, mut widest) = (0.0_f64, 0.0_f64);
        let mut moved = Vec::with_capacity(cols);
        for (j, &(g, _, pole, scale)) in columns.iter().enumerate() {
            let height = self.z * g.dot(self.z);
            let mut away = near;
            let far = bases.iter().map(|b| (g - *b).length()).fold(0.0, f64::max);
            for (k, arc) in arcs.iter().enumerate() {
                let p = [at(2 * k, j)?, at(2 * k + 1, j)?, at(2 * k + 2, j)?];
                for (p, a) in p.iter().zip(&arc.at) {
                    away = away.max((*p - height - *a * scale).length());
                }
                if !pole {
                    if !scale.positive() {
                        return None;
                    }
                    let reach = far + away + across;
                    round = round.max(arc.off(p, scale, (ratio, reach), size));
                }
            }
            widest = widest.max(far + away);
            moved.push(away);
        }
        let largest = columns.iter().map(|c| c.3).fold(0.0, f64::max);
        let stands = moved.iter().copied().fold(0.0, f64::max)
            + apart * self.radius * largest
            + 4.0 * ratio * widest;

        // Along the meridian, a knot span at a time.
        let ks = knots.knots();
        let mut along = 0.0_f64;
        for (m, pair) in ks.windows(2).enumerate().skip(p) {
            let &[lo, hi] = pair else {
                return None;
            };
            if lo.partial_cmp(&hi) != Some(std::cmp::Ordering::Less) || m >= cols {
                continue;
            }
            let active = m - p..=m;
            let (mut e, mut least, mut most) = (0.0_f64, f64::INFINITY, 0.0_f64);
            let mut reach = 0.0_f64;
            let first = columns.get(m - p)?.0;
            for (c, away) in columns.get(active.clone())?.iter().zip(moved.get(active)?) {
                e = e.max(*away);
                (least, most) = (least.min(c.1), most.max(c.1));
                reach = reach.max((c.0 - first).length());
            }
            let mut support = f64::INFINITY;
            for j in m + 1 - p..=m {
                support = support.min(ks.get(j + p)? - ks.get(j)?);
            }
            // the points' displacements, and what the weights' differences move the points by
            let speed = degree * most / (least * support) * (4.0 * e + 8.0 * ratio * (reach + e));
            let slowest = meridian.slowest(lo, hi, HALVINGS)?;
            along = along.max(speed / slowest + 2.0 * ratio);
        }
        let off = Off {
            turned: normal_off(round, along)? + apart,
            moved: stands,
        };
        off.at(1.0).is_finite().then_some(off)
    }
}

impl Meridian<'_> {
    /// A lower bound of the generator's speed in its half-plane over `[a, b]`, a stretch of one
    /// knot span read on that span alone, within a factor of the speed met there; `None` where
    /// none is found in `halvings`.
    fn slowest(&self, a: f64, b: f64, halvings: u32) -> Option<f64> {
        let mid = 0.5 * (a + b);
        let z = self.x.cross(self.t);
        let g = self.profile.point_within(D1::u(Ivl::new(a, b)), (a, b));
        let g = g.map(|c| c.du).to_vec();
        let lift = |v: Vec3| v.map(Ivl::from);
        let (across, up) = (lift(self.x).dot(g), lift(z).dot(g));
        let low = hypot(across.mig(), up.mig());
        let dg = self.profile.point_within(D1::u(mid), (a, b));
        let dg = dg.map(|c| c.du).to_vec();
        if low > 0.25 * dg.length() {
            return Some(low * (1.0 - ROUNDING));
        }
        if halvings == 0 || !(a < mid && mid < b) {
            return None;
        }
        Some(
            self.slowest(a, mid, halvings - 1)?
                .min(self.slowest(mid, b, halvings - 1)?),
        )
    }
}
