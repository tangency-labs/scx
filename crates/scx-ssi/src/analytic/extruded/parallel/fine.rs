// Written for solidcorex. Apache-2.0.
//! The heights of a generator over a plane, enclosed to twice the working precision (rows PF6749,
//! PF7048).
//!
//! A height read in doubles is known to the rounding of the coordinates it is the difference of: a
//! wall 10 from the origin that dips 1e-20 past a plane, or one that touches it, is at the plane to
//! rounding for some 1e-8 along itself, longer than a tolerance may be. The coordinates are exact
//! numbers all the same, and so is the curve they give: a rational one's are the numerators it is
//! evaluated from, `w P` rounded, and the weights. Here the differences are taken exactly and
//! the curve's algorithm (de Boor's, as a blossom) runs on pairs of doubles with a bound on what
//! is lost, so the dip is proved and the touch is known to some 1e-16 along the wall.

use scx_num::eft::{two_prod, two_sum};
use scx_num::interval::{Ivl, round_up};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;

/// A number within `r` of `h + l`.
#[derive(Clone, Copy, Debug)]
struct Ball {
    h: f64,
    l: f64,
    r: f64,
}

/// Above the relative rounding of the few operations on the low parts one sum or product makes, each
/// `2^-53` of a term counted in its bound.
const LOW: f64 = 4.0 * f64::EPSILON;

/// Above what a product may lose to underflow.
const LEAST: f64 = 1e-290;

impl Ball {
    const ZERO: Self = Self {
        h: 0.0,
        l: 0.0,
        r: 0.0,
    };

    const fn of(x: f64) -> Self {
        Self {
            h: x,
            l: 0.0,
            r: 0.0,
        }
    }

    /// `x - y`, exactly.
    fn between(x: f64, y: f64) -> Self {
        let (h, l) = two_sum(x, -y);
        Self { h, l, r: 0.0 }
    }

    /// `h` and the terms `low`, whose sum is taken in doubles, `r` the bounds held already.
    fn summed(h: f64, low: [f64; 3], r: f64) -> Self {
        let size = low[0].abs() + low[1].abs() + low[2].abs();
        let (h, l) = two_sum(h, low[0] + low[1] + low[2]);
        let r = if size == 0.0 {
            r
        } else {
            round_up(r + LOW * size)
        };
        Self { h, l, r }
    }

    fn add(self, o: Self) -> Self {
        let (h, e) = two_sum(self.h, o.h);
        let r = if self.r == 0.0 && o.r == 0.0 {
            0.0
        } else {
            round_up(self.r + o.r)
        };
        Self::summed(h, [e, self.l, o.l], r)
    }

    fn neg(self) -> Self {
        Self {
            h: -self.h,
            l: -self.l,
            r: self.r,
        }
    }

    fn mag(self) -> f64 {
        (self.h.abs() + self.l.abs() + self.r) * (1.0 + LOW)
    }

    fn mul(self, o: Self) -> Self {
        if self.mag() == 0.0 || o.mag() == 0.0 {
            return Self::ZERO;
        }
        let (h, e) = two_prod(self.h, o.h);
        let lost = (self.l * o.l).abs() + self.mag() * o.r + o.mag() * self.r;
        let r = lost * (1.0 + LOW) + LEAST;
        Self::summed(h, [e, self.h * o.l, self.l * o.h], r)
    }

    fn enclosed(self) -> Ivl {
        Ivl::from(self.h) + Ivl::from(self.l) + Ivl::new(-self.r, self.r)
    }
}

/// The numerators the curve `c` is evaluated from at its control point `i` ([`NurbsCurve::point`]:
/// a rational curve's stored `w P`, not its control point times the weight again), and the weight.
/// `None` for a weight that is not positive.
fn stored(c: &NurbsCurve<3>, i: usize) -> Option<([f64; 3], f64)> {
    let (Some(ws), Some(hs)) = (c.weights(), c.weighted_points()) else {
        return Some((*c.points().get(i)?, 1.0));
    };
    let (h, w) = (*hs.get(i)?, *ws.get(i)?);
    (w > 0.0 && w.is_finite()).then_some((h, w))
}

/// The weight times the height over the plane through `o` with normal `n` of control point `i`.
fn weighed(c: &NurbsCurve<3>, i: usize, o: Point3, n: Vec3) -> Option<[Ball; 2]> {
    let (h, w) = stored(c, i)?;
    let part = |h: f64, o: f64, n: f64| {
        let off = if w == 1.0 {
            Ball::between(h, o)
        } else {
            Ball::of(h).add(Ball::of(w).mul(Ball::of(o)).neg())
        };
        off.mul(Ball::of(n))
    };
    let height = part(h[0], o.x, n.x)
        .add(part(h[1], o.y, n.y))
        .add(part(h[2], o.z, n.z));
    Some([height, Ball::of(w)])
}

/// The height of `c`'s control point `i` over the plane through `o` with normal `n`, enclosed.
pub(super) fn height(c: &NurbsCurve<3>, i: usize, o: Point3, n: Vec3) -> Option<Ivl> {
    let [h, w] = weighed(c, i, o, n)?;
    Some(h.enclosed() / w.enclosed())
}

/// `e . n`, enclosed to twice the precision: 0 but for some 1e-290 where it is 0.
pub(super) fn dot(e: [f64; 3], n: Vec3) -> Ivl {
    dotted(e.map(Ball::of), n).enclosed()
}

/// `(q - p - e (to - from)) . n`: how far along `n` the point `q` is from `p` moved along `e`.
pub(super) fn slipped([p, q]: [[f64; 3]; 2], e: [f64; 3], [from, to]: [f64; 2], n: Vec3) -> Ivl {
    let [px, py, pz] = p;
    let [qx, qy, qz] = q;
    let d = [
        Ball::between(qx, px),
        Ball::between(qy, py),
        Ball::between(qz, pz),
    ];
    let way = dotted(e.map(Ball::of), n).mul(Ball::between(to, from));
    dotted(d, n).add(way.neg()).enclosed()
}

fn dotted([x, y, z]: [Ball; 3], n: Vec3) -> Ball {
    x.mul(Ball::of(n.x))
        .add(y.mul(Ball::of(n.y)))
        .add(z.mul(Ball::of(n.z)))
}

/// Whether `c` is evaluated from the same numbers at its control points `i` and `j`.
pub(super) fn one_point(c: &NurbsCurve<3>, i: usize, j: usize) -> bool {
    stored(c, i).is_some_and(|p| stored(c, j) == Some(p))
}

/// The generator's heights over a plane as a rational curve: at each control point its weight times
/// its height, and the weight.
pub(in crate::analytic) struct Fine<'a> {
    knots: &'a [f64],
    degree: usize,
    points: Vec<[Ball; 2]>,
}

impl<'a> Fine<'a> {
    /// The heights of `c` over the plane through `o` with normal `n` (as it is, near a unit). `None`
    /// for a weight that is not positive.
    pub(in crate::analytic) fn new(c: &'a NurbsCurve<3>, o: Point3, n: Vec3) -> Option<Self> {
        let points = (0..c.points().len())
            .map(|i| weighed(c, i, o, n))
            .collect::<Option<_>>()?;
        Some(Self {
            knots: c.knots(),
            degree: c.degree(),
            points,
        })
    }

    /// The control heights of the span from knot `i` on over `[a, b]` in it: the blossom's values at
    /// `a` as many times as is left and `b` the others. The span's heights over `[a, b]` lie in
    /// their hull.
    fn hull_in(&self, i: usize, [a, b]: [f64; 2]) -> Option<Ivl> {
        let p = self.degree;
        let from = i.checked_sub(p)?;
        let mut all: Option<Ivl> = None;
        let most = if a < b { p } else { 0 };
        for later in 0..=most {
            let mut d = self.points.get(from..=i)?.to_vec();
            for r in 1..=p {
                let t = if r <= later { b } else { a };
                for j in (r..=p).rev() {
                    let (lo, hi) = (*self.knots.get(from + j)?, *self.knots.get(i + 1 + j - r)?);
                    let over = Self::inverse(Ball::between(hi, lo))?;
                    let up = Ball::between(t, lo).mul(over);
                    let down = Ball::between(hi, t).mul(over);
                    let (x, y) = (*d.get(j - 1)?, *d.get(j)?);
                    let ([hx, wx], [hy, wy]) = (x, y);
                    let mix = |x: Ball, y: Ball| x.mul(down).add(y.mul(up));
                    *d.get_mut(j)? = [mix(hx, hy), mix(wx, wy)];
                }
            }
            let [height, weight] = *d.get(p)?;
            let weight = weight.enclosed();
            if weight.lo <= 0.0 {
                return None;
            }
            let h = height.enclosed() / weight;
            all = Some(all.map_or(h, |x| x.hull(h)));
        }
        all
    }

    /// `1 / x`, by one step of Newton's method on the pair, its own residual the bound.
    fn inverse(x: Ball) -> Option<Ball> {
        let q = 1.0 / x.h;
        if !q.is_finite() || q == 0.0 {
            return None;
        }
        let left = Ball::of(1.0).add(x.mul(Ball::of(q)).neg());
        let (h, l) = two_sum(q, (left.h + left.l) * q);
        let y = Ball { h, l, r: 0.0 };
        // |1/x - y| = |1 - x y| / |x|
        let off = Ball::of(1.0).add(x.mul(y).neg()).mag();
        let least = (x.h.abs() - x.l.abs() - x.r) * (1.0 - LOW);
        (least > 0.0).then(|| Ball {
            h,
            l,
            r: off / least * (1.0 + LOW),
        })
    }

    /// The heights over `[a, b]`, enclosed.
    pub(in crate::analytic) fn over(&self, [a, b]: [f64; 2]) -> Option<Ivl> {
        let mut all: Option<Ivl> = None;
        let last = self.points.len();
        for i in self.degree..last {
            let (lo, hi) = (*self.knots.get(i)?, *self.knots.get(i + 1)?);
            if lo >= hi || b < lo || a > hi {
                continue;
            }
            // a point at a knot is of the span after it, or of the last
            if a == b && a == hi && i + 1 < last {
                continue;
            }
            let h = self.hull_in(i, [a.max(lo), b.min(hi)])?;
            all = Some(all.map_or(h, |x| x.hull(h)));
        }
        all.filter(|h| h.is_finite())
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_nurbs::KnotVector;

    use super::*;

    /// `t (t - d)` at 10 from the origin, `d = 2^-32`: its heights are known far under their size,
    /// `d^2 / 4 = 2^-66`, where a double's are known to `2^-50`.
    #[test]
    fn a_dip_under_a_doubles_rounding_is_told() {
        let d = 1.0 / 4_294_967_296.0;
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![
            [0.0, 10.0, 0.0],
            [0.0, 10.0 - 0.5 * d, 0.0],
            [0.0, 11.0 - d, 0.0],
        ];
        let c = NurbsCurve::new(knots, points, None).unwrap();
        let fine = Fine::new(&c, Point3::new(0.0, 10.0, 0.0), Vec3::Y).unwrap();
        for (t, want) in [
            (0.5 * d, -0.25 * d * d),
            (2.0 * d, 2.0 * d * d),
            (0.5, 0.5 * (0.5 - d)),
        ] {
            let h = fine.over([t, t]).unwrap();
            assert!(
                h.lo <= want && want <= h.hi && h.hi - h.lo <= 1e-28 + 4e-15 * want.abs(),
                "{t}: {h:?}"
            );
        }
        let h = fine.over([0.25 * d, 0.75 * d]).unwrap();
        assert!(h.hi < 0.0 && h.lo <= -0.25 * d * d, "{h:?}");
        assert!(fine.over([d, d]).unwrap().mag() <= 1e-28);
        assert!(fine.over([0.0, 0.0]).unwrap().mag() <= 1e-280);
    }

    /// A rational curve is read from the numerators it is evaluated from, not from its control points
    /// times its weights: with every weight 3 the heights of `[a, b, a]` over 1 at the middle are
    /// `(a + b) / 2 - 1 = 5.55e-17`, those of the stored `3 a` and `3 b`, rounded, `-1.85e-17` (t2's
    /// control, PF6749).
    #[test]
    fn a_rational_curve_is_read_from_its_stored_numerators() {
        let (a, b) = (1.672_000_000_000_000_2, 0.327_999_999_999_999_96);
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[0.0, a, 0.0], [1.0, b, 0.0], [2.0, a, 0.0]];
        let o = Point3::new(0.0, 1.0, 0.0);
        for (weights, want) in [
            (Some(vec![3.0; 3]), -1.850_371_707_708_594e-17),
            (None, 5.551_115_123_125_783e-17),
        ] {
            let c = NurbsCurve::new(knots.clone(), points.clone(), weights).unwrap();
            let fine = Fine::new(&c, o, Vec3::Y).unwrap();
            let h = fine.over([0.5, 0.5]).unwrap();
            assert!(
                h.lo <= h.hi && (h.mid() - want).abs() <= 1e-30 && h.hi - h.lo <= 1e-28,
                "{want}: {h:?}"
            );
        }
    }

    /// A quarter circle's rational quadratic with a knot put in it, in the spans on both sides: the
    /// height over `y = 0` is `sin` of the angle whose half tangent the parameter gives.
    #[test]
    fn a_rational_span_is_read_on_both_sides_of_a_knot() {
        // weights 1, 1, 2 at (1, 0), (1, 1), (0, 1): x = (1 - t^2) / (1 + t^2), y = 2 t / (1 + t^2)
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
        // the blossom at (0,0), (0,1/2), (1/2,1), (1,1) of the numerators and of 1 + t^2
        let points = vec![
            [1.0, 0.0, 0.0],
            [1.0, 0.5, 0.0],
            [1.0 / 3.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        let c = NurbsCurve::new(knots, points, Some(vec![1.0, 1.0, 1.5, 2.0])).unwrap();
        let fine = Fine::new(&c, Point3::ORIGIN, Vec3::Y).unwrap();
        for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let h = fine.over([t, t]).unwrap();
            let want = 2.0 * t / (1.0 + t * t);
            assert!(
                (h.mid() - want).abs() <= 1e-15 && h.hi - h.lo <= 4e-15,
                "{t}: {h:?}"
            );
        }
        let h = fine.over([0.25, 0.75]).unwrap();
        assert!(
            h.lo <= 8.0 / 17.0 && 0.96 <= h.hi && h.lo >= 0.4 && h.hi <= 1.01,
            "{h:?}"
        );
    }
}
