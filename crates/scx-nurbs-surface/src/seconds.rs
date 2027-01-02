// Written for solidcorex. Apache-2.0.
//! Upper bounds on the lengths of a surface's second partials over a box of parameters
//! ([`NurbsSurface::second_partials_most`]), from its control points.
//!
//! [`NurbsSurface::partials_over`] sums a Taylor form in intervals, coordinate by coordinate,
//! so on a long box of a rational piece (an arc's sweep) its second partials are many times
//! the surface's own, and come down only with the box's size. Here the piece is restricted to
//! the box and the quotient's terms are combined as vectors with their slopes ([`Form`]), so
//! what cancels does, to second order in the size of the box.
//!
//! **Why.** On a box inside one piece, in `x` and `y` over `[-1, 1]`, write `S = A + z`,
//! `z = X / w`, `A` the affine function of the box's corners: it has no second partials, so
//! `z`'s are the surface's, and `z` is only as large as the surface bends. `X`, `w` and their
//! partials are Bezier polynomials there. An affine function's Bezier points are its values at
//! the points' own `(x_i, y_j)`, evenly spaced, so a polynomial is within the largest residual
//! of its Bezier points from any affine function ([`forms`]). The partials follow from those,
//! products and quotients of forms keeping what is affine and bounding the rest:
//!
//! - `w z_u = X_u - z w_u`,
//! - `w z_uu = X_uu - 2 w_u z_u - z w_uu`, and `z_uv`, `z_vv` alike.
//!
//! A form's length is at most its affine part's at a corner of the box, and its residual.
//!
//! **Rounding.** The restriction is `p` levels of convex combinations for each of a box's two
//! ends and each direction, each within a few ulps of the points it combines. That error is
//! charged to every control point, times the factors a partial takes of it; the few roundings
//! of each operation on forms are charged to its residual ([`ROUND`]).

use core::ops::{Add, Mul, Sub};

use scx_num::interval::Ivl;
use scx_num::vector3d::{Vec3, sqrt};

use crate::enclose::cuts;
use crate::{NurbsSurface, ParamAxis};

/// A few roundings' relative error.
const ROUND: f64 = 16.0 * f64::EPSILON;

/// The least share of its piece, each way, a box is grown to: differences of control points
/// closer than that are mostly rounding.
const LEAST: f64 = 1.0 / 1024.0;

/// What a [`Form`] is of: a vector or a number.
trait Value: Copy + Add<Output = Self> + Sub<Output = Self> + Mul<f64, Output = Self> {
    const ZERO: Self;
    fn size(self) -> f64;
}

impl Value for f64 {
    const ZERO: Self = 0.0;
    fn size(self) -> f64 {
        self.abs()
    }
}

impl Value for Vec3 {
    const ZERO: Self = Self::ZERO;
    fn size(self) -> f64 {
        sqrt(self.length_squared())
    }
}

/// A function of `x` and `y` over `[-1, 1]`, within `off` of `at + x dx + y dy`.
#[derive(Clone, Copy, Debug)]
struct Form<V> {
    at: V,
    dx: V,
    dy: V,
    off: f64,
}

impl<V: Value> Form<V> {
    const ZERO: Self = Self {
        at: V::ZERO,
        dx: V::ZERO,
        dy: V::ZERO,
        off: 0.0,
    };

    /// The form of points within `off` of the affine function but for their errors `err`.
    fn new(at: V, dx: V, dy: V, off: f64, err: f64) -> Self {
        let size = at.size() + dx.size() + dy.size() + off;
        Self {
            at,
            dx,
            dy,
            off: (off + err) * (1.0 + ROUND) + ROUND * size,
        }
    }

    /// The most its affine part moves from the middle.
    fn swing(self) -> f64 {
        self.dx.size() + self.dy.size()
    }

    /// The most its length can be, and a length it has somewhere.
    fn range(self) -> [f64; 2] {
        let at = |x: f64, y: f64| (self.at + self.dx * x + self.dy * y).size();
        let far = at(1.0, 1.0).max(at(1.0, -1.0));
        let far = far.max(at(-1.0, 1.0)).max(at(-1.0, -1.0));
        let round = ROUND * (self.at.size() + self.swing());
        [
            (far + self.off) * (1.0 + ROUND) + round,
            (far - self.off - round).max(0.0),
        ]
    }

    /// `self` times `k`.
    fn times(self, k: Form<f64>) -> Self {
        let (a, b) = (self.at.size(), self.swing());
        let (c, d) = (k.at.abs(), k.swing());
        Self {
            at: self.at * k.at,
            dx: self.dx * k.at + self.at * k.dx,
            dy: self.dy * k.at + self.at * k.dy,
            off: (b * d + (c + d) * self.off + k.off * (a + b + self.off)) * (1.0 + ROUND)
                + ROUND * (a + b) * (c + d),
        }
    }

    fn scaled(self, k: f64) -> Self {
        Self {
            at: self.at * k,
            dx: self.dx * k,
            dy: self.dy * k,
            off: self.off * k.abs() * (1.0 + ROUND),
        }
    }

    fn less(self, o: Self) -> Self {
        let size = self.at.size() + self.swing() + o.at.size() + o.swing();
        Self {
            at: self.at - o.at,
            dx: self.dx - o.dx,
            dy: self.dy - o.dy,
            off: (self.off + o.off) * (1.0 + ROUND) + ROUND * size,
        }
    }
}

impl Form<f64> {
    /// `1 / self`, which is at least `least > 0`.
    ///
    /// With `self = a (1 + e)`, `1 / self = (1 - e) / a + e^2 / self`.
    fn inverse(self, least: f64) -> Self {
        let a = self.at;
        let k = 1.0 / a;
        let e = (self.swing() + self.off) / a;
        Self {
            at: k,
            dx: -self.dx * k * k,
            dy: -self.dy * k * k,
            off: (self.off * k * k + e * e / least) * (1.0 + ROUND) + ROUND * k * (1.0 + e),
        }
    }
}

/// The forms of the polynomials whose Bezier points are `points`, rows of `columns`, each within
/// `err` of its own: of the first three coordinates and of the last. Their affine parts are the
/// least squares fit's on the even grid.
fn forms(points: &[Point], columns: usize, err: (f64, f64)) -> (Form<Vec3>, Form<f64>) {
    let rows = points.len() / columns;
    // A point's place along each way, `-1` to `1`, the middle for a single one.
    let step = |n: usize| if n > 1 { 2.0 / (n - 1) as f64 } else { 0.0 };
    let from = |n: usize| if n > 1 { -1.0 } else { 0.0 };
    let (sx, sy, x0, y0) = (step(rows), step(columns), from(rows), from(columns));
    let (mut at, mut dx, mut dy) = ([0.0; 4], [0.0; 4], [0.0; 4]);
    let (mut xx, mut yy) = (0.0f64, 0.0f64);
    for (i, row) in points.chunks_exact(columns).enumerate() {
        let x = x0 + sx * i as f64;
        for (j, p) in row.iter().enumerate() {
            let y = y0 + sy * j as f64;
            at = each(at, *p, |s, p| s + p);
            dx = each(dx, *p, |s, p| s + x * p);
            dy = each(dy, *p, |s, p| s + y * p);
            xx += x * x;
            yy += y * y;
        }
    }
    let over = |v: Point, n: f64| v.map(|v| if n > 0.0 { v / n } else { 0.0 });
    let (at, dx, dy) = (over(at, points.len() as f64), over(dx, xx), over(dy, yy));
    let (mut off, mut off_w) = (0.0f64, 0.0f64);
    for (i, row) in points.chunks_exact(columns).enumerate() {
        let x = x0 + sx * i as f64;
        for (j, p) in row.iter().enumerate() {
            let y = y0 + sy * j as f64;
            let rest = each(sub(*p, at), dx, |r, d| r - x * d);
            let [a, b, c, w] = each(rest, dy, |r, d| r - y * d);
            off = off.max(a * a + b * b + c * c);
            off_w = off_w.max(w.abs());
        }
    }
    let xyz = |[x, y, z, _]: Point| Vec3::new(x, y, z);
    (
        Form::new(xyz(at), xyz(dx), xyz(dy), sqrt(off), err.0),
        Form::new(at[3], dx[3], dy[3], off_w, err.1),
    )
}

/// `w X` and `w`.
type Point = [f64; 4];

/// `f` of each coordinate of `a` and `b`.
#[inline]
fn each([ax, ay, az, aw]: Point, [bx, by, bz, bw]: Point, f: impl Fn(f64, f64) -> f64) -> Point {
    [f(ax, bx), f(ay, by), f(az, bz), f(aw, bw)]
}

#[inline]
fn mix(a: Point, b: Point, t: f64) -> Point {
    each(a, b, |a, b| (1.0 - t) * a + t * b)
}

/// The points `p`, a piece's on its knots `t` (`p[i]` the blossom at `t[i..i + p]`, the piece
/// on `[t[p - 1], t[p]]`), made its Bezier points on `[a, b]` inside it.
fn restrict(p: &mut [Point], t: &[f64], a: f64, b: f64) -> Option<()> {
    let n = p.len() - 1;
    // At `a`: `p[i]` becomes the blossom at `a` `n - i` times and the `i` knots from `t[n]` on.
    for r in 1..=n {
        let t_lo = t.get(r - 1..n)?;
        let t_hi = t.get(n..2 * n - r + 1)?;
        for i in 0..=n - r {
            let (lo, hi) = (*t_lo.get(i)?, *t_hi.get(i)?);
            let frac = ((a - lo) / (hi - lo)).clamp(0.0, 1.0);
            let (head, tail) = p.split_at_mut_checked(i + 1)?;
            let x = head.last_mut()?;
            let next = *tail.first()?;
            *x = mix(*x, next, frac);
        }
    }
    // At `b`: `p[i]` becomes the one at `a` `n - i` times and `b` `i` times.
    let ba = b - a;
    for r in 1..=n {
        let t_hi = t.get(n..2 * n - r + 1)?;
        for i in (r..=n).rev() {
            let hi = *t_hi.get(i - r)?;
            let frac = (ba / (hi - a)).clamp(0.0, 1.0);
            let (head, tail) = p.split_at_mut_checked(i)?;
            let before = *head.last()?;
            let x = tail.first_mut()?;
            *x = mix(before, *x, frac);
        }
    }
    Some(())
}

/// The Bezier points `net`, `(p + 1)` by `(q + 1)`, of `w S` and `w`, as those of
/// `w (S - flat)` and `w`, a degree up each way, written into `out`.
fn about(
    net: &[Point],
    (p, q): (usize, usize),
    flat: Form<Vec3>,
    out: &mut Vec<Point>,
) -> Option<()> {
    let at = |x: f64, y: f64| flat.at + flat.dx * x + flat.dy * y;
    let ends = [
        [at(-1.0, -1.0), at(-1.0, 1.0)],
        [at(1.0, -1.0), at(1.0, 1.0)],
    ];
    out.clear();
    out.reserve((p + 2) * (q + 2));
    for i in 0..=p + 1 {
        let a = i as f64 / (p + 1) as f64;
        for j in 0..=q + 1 {
            let b = j as f64 / (q + 1) as f64;
            let mut to = [0.0; 4];
            for (di, (row, share)) in ends.iter().zip([1.0 - a, a]).enumerate() {
                for (dj, (end, part)) in row.iter().zip([1.0 - b, b]).enumerate() {
                    let k = share * part;
                    if k > 0.0 {
                        let &[x, y, z, w] = net.get((i - di) * (q + 1) + j - dj)?;
                        let x = Vec3::new(x, y, z) - *end * w;
                        for (to, c) in to.iter_mut().zip([x.x, x.y, x.z, w]) {
                            *to += k * c;
                        }
                    }
                }
            }
            out.push(to);
        }
    }
    Some(())
}

#[inline]
fn sub(a: Point, b: Point) -> Point {
    each(a, b, |a, b| a - b)
}

/// The partial of order `(m, n)` by the parameters of the Bezier points `net`, `p + 1` by
/// `q + 1` and each within `err` of its own, over a box `hu` by `hv`: the first three
/// coordinates' form and the last's.
fn partial(
    net: &[Point],
    (p, q): (usize, usize),
    (m, n): (usize, usize),
    (hu, hv): (f64, f64),
    err: (f64, f64),
    points: &mut Vec<Point>,
) -> Option<(Form<Vec3>, Form<f64>)> {
    if m > p || n > q {
        return Some((Form::ZERO, Form::ZERO));
    }
    let times = |d: usize, m: usize, h: f64| match m {
        0 => 1.0,
        1 => d as f64 / h,
        _ => (d * (d - 1)) as f64 / (h * h),
    };
    let k = times(p, m, hu) * times(q, n, hv);
    points.clear();
    let columns = q + 1;
    let rows = net.get(..(p + 1 - m) * columns)?;
    for (i, row) in rows.chunks_exact(columns).enumerate() {
        let ahead = |a: usize| net.get((i + a) * columns..(i + a + 1) * columns);
        // The row's differences along the rows' order, then along it.
        let (by1, by2) = (ahead(1.min(m))?, ahead(m)?);
        let down = |j: usize| -> Option<Point> {
            let (a, b, c) = (row.get(j)?, by1.get(j)?, by2.get(j)?);
            Some(match m {
                0 => *a,
                1 => sub(*b, *a),
                _ => sub(sub(*c, *b), sub(*b, *a)),
            })
        };
        for j in 0..columns - n {
            let d = match n {
                0 => down(j)?,
                1 => sub(down(j + 1)?, down(j)?),
                _ => {
                    let b = down(j + 1)?;
                    sub(sub(down(j + 2)?, b), sub(b, down(j)?))
                }
            };
            points.push(d.map(|d| d * k));
        }
    }
    // The coefficients' sizes sum to `2^(m + n)`.
    let s = f64::from(1u32 << (m + n)) * k * (1.0 + ROUND);
    Some(forms(points, q + 1 - n, (s * err.0, s * err.1)))
}

/// Reusable scratch buffers across pieces of [`NurbsSurface::second_partials_most`].
struct SecondsScratch {
    net: Vec<Point>,
    line: Vec<Point>,
    shifted: Vec<Point>,
    points: Vec<Point>,
}

impl NurbsSurface<3> {
    /// Upper bounds on `|S_uu|`, `|S_uv|` and `|S_vv|` over the box `uv` of the domain, from
    /// either side of a knot line in it, then a length each has about somewhere in it, or 0.
    /// `None` where the box is not in the domain, a weight is not positive or a bound is not
    /// finite.
    ///
    /// A box much smaller than its piece is bounded with a little of the piece about it.
    #[must_use]
    pub fn second_partials_most(&self, uv: [Ivl; 2]) -> Option<[[f64; 3]; 2]> {
        let (ku, kv) = (
            self.knot_vector(ParamAxis::U),
            self.knot_vector(ParamAxis::V),
        );
        let [u, v] = uv;
        let us = cuts(ParamAxis::U, ku, u, 0).ok()?;
        let vs = cuts(ParamAxis::V, kv, v, 0).ok()?;
        let mut scratch = SecondsScratch {
            net: Vec::with_capacity((ku.degree() + 1) * (kv.degree() + 1)),
            line: Vec::with_capacity(ku.degree() + 1),
            shifted: Vec::with_capacity((ku.degree() + 2) * (kv.degree() + 2)),
            points: Vec::with_capacity((ku.degree() + 2) * (kv.degree() + 2)),
        };
        let mut most = [[0.0f64; 3]; 2];
        for (ur, su) in us {
            for (vr, sv) in vs.clone() {
                let piece = self.piece_most([su, sv], [ur, vr], &mut scratch)?;
                for (m, p) in most.as_flattened_mut().iter_mut().zip(piece.as_flattened()) {
                    *m = m.max(*p);
                }
            }
        }
        Some(most)
    }

    /// [`NurbsSurface::second_partials_most`] on the box `uv` of the piece on the spans `su`
    /// and `sv`.
    fn piece_most(
        &self,
        [su, sv]: [usize; 2],
        [u, v]: [Ivl; 2],
        scratch: &mut SecondsScratch,
    ) -> Option<[[f64; 3]; 2]> {
        let SecondsScratch {
            net,
            line,
            shifted,
            points: pts_buf,
        } = scratch;
        let (ku, kv) = (
            self.knot_vector(ParamAxis::U),
            self.knot_vector(ParamAxis::V),
        );
        let (p, q) = (ku.degree(), kv.degree());
        let grown = |t: Ivl, knots: &[f64], s: usize| -> Option<(f64, f64)> {
            let (lo, hi) = (*knots.get(s)?, *knots.get(s + 1)?);
            let short = (LEAST * (hi - lo) - (t.hi - t.lo)).max(0.0);
            Some(((t.lo - short).max(lo), (t.hi + short).min(hi)))
        };
        let ((a, b), (c, d)) = (grown(u, ku.knots(), su)?, grown(v, kv.knots(), sv)?);
        let h = (b - a, d - c);

        // The piece's points about its first.
        let (points, weights) = (self.points(), self.weights().map(crate::Net::points));
        let columns = points.ncols();
        let first = (su - p) * columns + (sv - q);
        let o = Vec3::from(*points.points().get(first)?);
        let (mut size, mut heavy) = (0.0f64, 0.0f64);
        net.clear();
        for i in 0..=p {
            let at = first + i * columns;
            for j in at..=at + q {
                let w = match weights {
                    Some(w) => *w.get(j)?,
                    None => 1.0,
                };
                if w.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                    return None;
                }
                let x = (Vec3::from(*points.points().get(j)?) - o) * w;
                size = size.max(x.size());
                heavy = heavy.max(w);
                net.push([x.x, x.y, x.z, w]);
            }
        }
        let tv = kv.knots().get(sv + 1 - q..=sv + q)?;
        for row in net.chunks_exact_mut(q + 1) {
            restrict(row, tv, c, d)?;
        }
        let tu = ku.knots().get(su + 1 - p..=su + p)?;
        for j in 0..=q {
            line.clear();
            line.extend(net.iter().skip(j).step_by(q + 1));
            restrict(line, tu, a, b)?;
            for (x, l) in net.iter_mut().skip(j).step_by(q + 1).zip(line.iter()) {
                *x = *l;
            }
        }

        // About the affine function through the middles of its corners.
        let ulps = (8 * (p + q) + 16) as f64 * f64::EPSILON;
        let least = net.iter().map(|p| p[3]).fold(f64::INFINITY, f64::min) - ulps * heavy;
        if least.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return None;
        }
        let corner = |i: usize, j: usize| -> Option<Vec3> {
            let &[x, y, z, w] = net.get(i * (q + 1) + j)?;
            Some(Vec3::new(x, y, z) * (0.25 / w))
        };
        let (s00, s01) = (corner(0, 0)?, corner(0, q)?);
        let (s10, s11) = (corner(p, 0)?, corner(p, q)?);
        let flat = Form {
            at: s00 + s01 + s10 + s11,
            dx: s10 + s11 - s00 - s01,
            dy: s01 + s11 - s00 - s10,
            off: 0.0,
        };
        about(net, (p, q), flat, shifted)?;
        let net = shifted.as_slice();
        let (p, q) = (p + 1, q + 1);
        let mut reach = 0.0f64;
        for &[x, y, z, w] in net {
            reach = reach.max(Vec3::new(x, y, z).size() / w);
        }
        let err = (
            ulps * (size + (flat.at.size() + flat.swing()) * heavy),
            ulps * heavy,
        );

        let mut part = |m, n| partial(net, (p, q), (m, n), h, err, pts_buf);
        let (x, w) = part(0, 0)?;
        let (x_u, w_u) = part(1, 0)?;
        let (x_v, w_v) = part(0, 1)?;
        let (x_uu, w_uu) = part(2, 0)?;
        let (x_uv, w_uv) = part(1, 1)?;
        let (x_vv, w_vv) = part(0, 2)?;
        let under = w.inverse(least);
        // Also in the ball that holds its projected points, on a box the weights vary over.
        let ball = Form {
            off: (reach + (err.0 + reach * err.1) / least) * (1.0 + ROUND),
            ..Form::ZERO
        };
        let z = x.times(under);
        let z = if z.off <= ball.off { z } else { ball };
        let z_u = x_u.less(z.times(w_u)).times(under);
        let z_v = x_v.less(z.times(w_v)).times(under);
        let uu = x_uu.less(z_u.times(w_u).scaled(2.0)).less(z.times(w_uu));
        let uv = x_uv
            .less(z_v.times(w_u))
            .less(z_u.times(w_v))
            .less(z.times(w_uv));
        let vv = x_vv.less(z_v.times(w_v).scaled(2.0)).less(z.times(w_vv));
        let [uu, uv, vv] = [uu, uv, vv].map(|n| n.times(under).range());
        let out = [[uu[0], uv[0], vv[0]], [uu[1], uv[1], vv[1]]];
        out[0].iter().all(|x| x.is_finite()).then_some(out)
    }
}

#[cfg(test)]
mod tests {
    use scx_base::hash::Rng;
    use scx_nurbs::{Approach, KnotVector};
    use scx_testkit::data::SurfaceData;
    use scx_testkit::sample::{self, Knots, Spec, Weights};

    use super::*;
    use crate::Net;

    const SIDES: [Approach; 2] = [Approach::Above, Approach::Below];

    /// `None` for a net the library does not take (a knot repeated past its degree).
    fn surface(d: &SurfaceData<3>) -> Option<NurbsSurface<3>> {
        let u = KnotVector::new(d.degrees.0, d.knots_u.clone()).ok()?;
        let v = KnotVector::new(d.degrees.1, d.knots_v.clone()).ok()?;
        let (rows, cols) = (u.point_count(), v.point_count());
        let points = Net::new(rows, cols, d.points.clone()).ok()?;
        let weights = d.weights.clone().map(|w| Net::new(rows, cols, w).unwrap());
        NurbsSurface::new(u, v, points, weights).ok()
    }

    /// The largest `|S_uu|`, `|S_uv|` and `|S_vv|` sampled over the box.
    fn sampled(s: &NurbsSurface<3>, [u, v]: [Ivl; 2], n: u32) -> [f64; 3] {
        let at = |t: Ivl, i: u32| {
            let x = f64::from(i) / f64::from(n);
            (t.lo + x * (t.hi - t.lo)).clamp(t.lo, t.hi)
        };
        let mut most = [0.0_f64; 3];
        for i in 0..=n {
            for j in 0..=n {
                for side in [0, 1, 2, 3].map(|k| [SIDES[k % 2], SIDES[k / 2]]) {
                    let jet = s.jet::<2>([at(u, i), at(v, j)], side).unwrap();
                    for (m, (a, b)) in most.iter_mut().zip([(2, 0), (1, 1), (0, 2)]) {
                        let d = jet.get(a, b).unwrap();
                        *m = m.max(d.iter().map(|x| x * x).sum::<f64>().sqrt());
                    }
                }
            }
        }
        most
    }

    /// Over random boxes, across knot lines too, the bounds hold for polynomial and rational
    /// nets of degrees 1 to 5; only a box whose sampled second partials are rounding may exceed
    /// them, by rounding.
    #[test]
    fn the_bounds_hold() {
        let mut rng = Rng::new(11);
        let (mut asked, mut answered) = (0, 0);
        for (p, q) in [(1, 2), (2, 2), (3, 2), (3, 3), (5, 3)] {
            for knots in [Knots::Uniform, Knots::Clustered, Knots::Multiple] {
                for weights in [Weights::Unit, Weights::Moderate] {
                    let spec = |degree| Spec {
                        degree,
                        count: degree + 4,
                        knots,
                    };
                    let d = sample::surface(&mut rng, (spec(p), spec(q)), weights);
                    let Some(s) = surface(&d) else { continue };
                    for k in 0..24 {
                        let width = [1.0, 0.3, 0.02, 0.0][k % 4];
                        let mut range = |axis| {
                            let d = s.knot_vector(axis).domain();
                            let (lo, hi) = (d.min(), d.max());
                            let a = lo + rng.next_f64() * (1.0 - width) * (hi - lo);
                            Ivl::new(a, (a + width * (hi - lo)).min(hi))
                        };
                        let uv = [range(ParamAxis::U), range(ParamAxis::V)];
                        asked += 1;
                        let Some([most, _]) = s.second_partials_most(uv) else {
                            continue;
                        };
                        answered += 1;
                        let got = sampled(&s, uv, 12);
                        for (g, m) in got.iter().zip(most) {
                            assert!(*g <= m * (1.0 + 1e-9) + 1e-9, "{p} {q} {got:?} {most:?}");
                        }
                    }
                }
            }
        }
        assert!(answered == asked, "{answered} of {asked}");
    }

    /// A quarter of a cylinder of radius 2 and length 400, its arc rational.
    fn strip() -> NurbsSurface<3> {
        let arc = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [[2.0, 0.0], [2.0, 2.0], [0.0, 2.0]]
            .into_iter()
            .flat_map(|[x, y]| [[x, y, 0.0], [x, y, 400.0]]);
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let weights = Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap();
        NurbsSurface::new(
            arc,
            line,
            Net::new(3, 2, points.collect()).unwrap(),
            Some(weights),
        )
        .unwrap()
    }

    /// The bound of a strip 200 times as long as it is wide is of its width's size, not of its
    /// length's: close to the truth over the arc, and nothing but rounding along the line.
    #[test]
    fn a_long_strip_is_bounded_by_its_width() {
        let s = strip();
        for a in [0.0, 0.25, 0.625] {
            let uv = [Ivl::new(a, a + 0.125), Ivl::new(0.0, 1.0)];
            let [most, reached] = s.second_partials_most(uv).unwrap();
            let got = sampled(&s, uv, 16);
            assert!(
                got[0] <= most[0] && most[0] <= 1.5 * got[0],
                "{got:?} {most:?}"
            );
            assert!(
                reached[0] <= most[0] && reached[0] >= 0.5 * got[0],
                "{reached:?}"
            );
            assert!(most[1] <= 1e-8 && most[2] <= 1e-8, "{most:?}");
        }
    }

    /// No bound outside the domain or with a weight that is not positive.
    #[test]
    fn a_box_outside_or_a_bad_weight_has_no_bound() {
        let s = strip();
        let unit = Ivl::new(0.0, 1.0);
        assert!(s.second_partials_most([unit, unit]).is_some());
        assert!(s.second_partials_most([Ivl::new(0.5, 1.5), unit]).is_none());
        assert!(
            s.second_partials_most([unit, Ivl::new(-0.1, 0.5)])
                .is_none()
        );
        let weights = Net::new(3, 2, vec![1.0, 1.0, -0.2, 0.7, 1.0, 1.0]).unwrap();
        let bad = NurbsSurface::new(
            s.knot_vector(ParamAxis::U).clone(),
            s.knot_vector(ParamAxis::V).clone(),
            s.points().clone(),
            Some(weights),
        );
        if let Ok(bad) = bad {
            assert!(bad.second_partials_most([unit, unit]).is_none());
        }
    }
}
