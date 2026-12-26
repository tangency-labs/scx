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

use scx_num::budget::Budget;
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

/// The share of a span a turn of the height is found to.
const TURN: f64 = 1.0 / 1_099_511_627_776.0;

/// Above what a product may lose to underflow. A product of two doubles as large as this loses
/// nothing: its last bit is over `2^-1074`.
const LEAST: f64 = 1e-290;

/// Whether `x y` loses nothing to underflow.
fn kept(x: f64, y: f64) -> bool {
    x == 0.0 || y == 0.0 || (x * y).abs() >= LEAST
}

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

    /// `x`, exactly.
    fn whole(x: u64) -> Self {
        let (h, l) = two_sum((x >> 32) as f64 * 4_294_967_296.0, (x & 0xffff_ffff) as f64);
        Self { h, l, r: 0.0 }
    }

    /// Zero, and known to be.
    fn is_zero(self) -> bool {
        self.h == 0.0 && self.l == 0.0 && self.r == 0.0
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
        let whole = kept(self.h, o.h)
            && kept(self.h, o.l)
            && kept(self.l, o.h)
            && kept(self.l, o.l)
            && kept(self.mag(), o.r)
            && kept(o.mag(), self.r);
        // two numbers whose product is a pair are multiplied exactly: a zero after it is one
        let r = lost * (1.0 + LOW) + if whole { 0.0 } else { LEAST };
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

/// `n` over `k`, exactly, or `None` where it does not fit.
fn choose(n: usize, k: usize) -> Option<u64> {
    (0..k).try_fold(1_u64, |c, i| {
        Some(c.checked_mul((n - i) as u64)? / (i + 1) as u64)
    })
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

    /// The weighted control heights, and weights, of the span from knot `i` on over `[a, b]` in it:
    /// the blossom's values at `a` as many times as is left and `b` the others.
    fn control(&self, i: usize, [a, b]: [f64; 2]) -> Option<Vec<[Ball; 2]>> {
        let p = self.degree;
        let from = i.checked_sub(p)?;
        let most = if a < b { p } else { 0 };
        let mut all = Vec::with_capacity(most + 1);
        for later in 0..=most {
            let mut d = self.points.get(from..=i)?.to_vec();
            for r in 1..=p {
                let t = if r <= later { b } else { a };
                for j in (r..=p).rev() {
                    let (lo, hi) = (*self.knots.get(from + j)?, *self.knots.get(i + 1 + j - r)?);
                    let [down, up] = Self::shares([lo, hi], t)?;
                    let (x, y) = (*d.get(j - 1)?, *d.get(j)?);
                    let ([hx, wx], [hy, wy]) = (x, y);
                    let mix = |x: Ball, y: Ball| x.mul(down).add(y.mul(up));
                    *d.get_mut(j)? = [mix(hx, hy), mix(wx, wy)];
                }
            }
            all.push(*d.get(p)?);
        }
        Some(all)
    }

    /// How much of `hi` and how much of `lo` is in `t`, `lo` first: `(hi - t) / (hi - lo)` and
    /// `(t - lo) / (hi - lo)`.
    fn shares([lo, hi]: [f64; 2], t: f64) -> Option<[Ball; 2]> {
        let over = Self::inverse(Ball::between(hi, lo))?;
        Some([
            Ball::between(hi, t).mul(over),
            Ball::between(t, lo).mul(over),
        ])
    }

    /// The hull of the span's control heights over `[a, b]`: the heights there lie in it.
    fn hull_in(&self, i: usize, over: [f64; 2]) -> Option<Ivl> {
        let mut all: Option<Ivl> = None;
        for [height, weight] in self.control(i, over)? {
            let weight = weight.enclosed();
            if weight.lo <= 0.0 {
                return None;
            }
            let h = height.enclosed() / weight;
            all = Some(all.map_or(h, |x| x.hull(h)));
        }
        all
    }

    /// The Bernstein coefficients over `[a, b]`, in the span from knot `i` on, of the height's
    /// derivative times what is positive all over it: the steps of the control heights, or of a
    /// rational curve's `H / W` the numerator `H' W - H W'`. `None` for a rational one of so high a
    /// degree that its binomials do not fit 64 bits.
    fn slopes(&self, i: usize, over: [f64; 2]) -> Option<Vec<Ball>> {
        let net = self.control(i, over)?;
        let step = |k: usize, of: usize| -> Option<Ball> {
            Some(net.get(k + 1)?.get(of)?.add(net.get(k)?.get(of)?.neg()))
        };
        let p = self.degree;
        let from = i.checked_sub(p)?;
        let first = self.points.get(from)?[1].h;
        if self.points.get(from..=i)?.iter().all(|[_, w]| w.h == first) {
            return (0..p).map(|k| step(k, 0)).collect();
        }
        let mut all = vec![Ball::ZERO; 2 * p];
        for k in 0..p {
            let (dh, dw) = (step(k, 0)?, step(k, 1)?);
            for (j, &[h, w]) in net.iter().enumerate() {
                let ways = choose(p - 1, k)?.checked_mul(choose(p, j)?)?;
                let share =
                    Ball::whole(ways).mul(Self::inverse(Ball::whole(choose(2 * p - 1, k + j)?))?);
                let term = dh.mul(w).add(h.mul(dw).neg()).mul(share);
                let sum = all.get_mut(k + j)?;
                *sum = sum.add(term);
            }
        }
        Some(all)
    }

    /// The Bernstein coefficients `d` over `[a, b]`, over `[a, m]` and over `[m, b]`.
    fn split(d: &[Ball], over: [f64; 2], m: f64) -> Option<[Vec<Ball>; 2]> {
        let [down, up] = Self::shares(over, m)?;
        let mut row = d.to_vec();
        let (mut low, mut high) = (Vec::with_capacity(d.len()), Vec::with_capacity(d.len()));
        while let (Some(&x), Some(&y)) = (row.first(), row.last()) {
            low.push(x);
            high.push(y);
            row = row
                .windows(2)
                .filter_map(|w| match w {
                    [x, y] => Some(x.mul(down).add(y.mul(up))),
                    _ => None,
                })
                .collect();
        }
        high.reverse();
        Some([low, high])
    }

    /// The stretches of `[a, b]` outside which the height is proved to rise or to fall all the way
    /// from one knot or stretch to the next, in order: each no longer than [`TURN`] of its span, or
    /// one where nothing is told of the height's slope, as where the height is the same all along
    /// it. `None` where `budget` runs out first.
    pub(super) fn turns(&self, [a, b]: [f64; 2], budget: &mut Budget) -> Option<Vec<[f64; 2]>> {
        let mut flat: Vec<[f64; 2]> = Vec::new();
        for i in self.degree..self.points.len() {
            let (lo, hi) = (*self.knots.get(i)?, *self.knots.get(i + 1)?);
            if lo >= hi || b <= lo || a >= hi {
                continue;
            }
            let over = [a.max(lo), b.min(hi)];
            let mut open = vec![(over, self.slopes(i, over)?)];
            // Where the last stretch told ends, and whether the height rises over it.
            let mut last: Option<(f64, bool)> = None;
            while let Some(([s, t], d)) = open.pop() {
                budget.charge(1).ok()?;
                // An enclosure widens zero, so one known to be zero is told first. Any other that may
                // be on either side leaves the slope's sign open, however small it is.
                let side = |x: &Ball| {
                    if x.is_zero() {
                        Ivl::from(0.0)
                    } else {
                        x.enclosed()
                    }
                };
                let sides: Vec<Ivl> = d.iter().map(side).collect();
                let (up, down) = (
                    sides.iter().any(|x| x.lo > 0.0),
                    sides.iter().any(|x| x.hi < 0.0),
                );
                // One coefficient off zero and none on the other side of it: the slope has that
                // sign all over the inside.
                let rises = up && sides.iter().all(|x| x.lo >= 0.0);
                if rises || (down && sides.iter().all(|x| x.hi <= 0.0)) {
                    // Rising up to where it falls from: it turns at that very point.
                    if last.is_some_and(|(end, rose)| end == s && rose != rises) {
                        flat.push([s, s]);
                    }
                    last = Some((t, rises));
                    continue;
                }
                let m = 0.5 * (s + t);
                if !(up || down) || t - s <= TURN * (hi - lo) || m <= s || m >= t {
                    match flat.last_mut() {
                        Some(before) if before[1] == s => before[1] = t,
                        _ => flat.push([s, t]),
                    }
                    continue;
                }
                let [low, high] = Self::split(&d, [s, t], m)?;
                open.push(([m, t], high));
                open.push(([s, m], low));
            }
        }
        Some(flat)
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
            r: if off == 0.0 {
                0.0
            } else {
                round_up(off / least * (1.0 + LOW))
            },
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

    /// A height that leaves zero as a cube rises from there on, with no turn. Of the same cube and
    /// one rounding of a coordinate, `+-3 r t (1 - t)^2 + t^3 / 100`, the falling one turns once, at
    /// `sqrt(100 r)` or so, where a double's height is flat for 1e-5.
    #[test]
    fn a_cubic_start_turns_where_its_rounding_does_or_nowhere() {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let r = 1.0_f64 / 562_949_953_421_312.0;
        for (off, want) in [(0.0, None), (r, None), (-r, Some((100.0 * r).sqrt()))] {
            let points = vec![
                [0.0, 10.0, 0.0],
                [1.0, 10.0 + off, 0.0],
                [2.0, 10.0, 0.0],
                [3.0, 10.01, 0.0],
            ];
            let c = NurbsCurve::new(knots.clone(), points, None).unwrap();
            let fine = Fine::new(&c, Point3::new(0.0, 10.0, 0.0), Vec3::Y).unwrap();
            let mut budget = Budget::new(400);
            let flat = fine.turns([0.0, 1.0], &mut budget).unwrap();
            match (want, &flat[..]) {
                (None, []) => {}
                (Some(t), &[[a, b]]) => {
                    assert!((a - t).abs() <= 1e-5 * t && b - a <= 1e-11, "{t}: {flat:?}");
                }
                _ => panic!("{off} {want:?}: {flat:?}"),
            }
        }
    }

    /// A height that turns at the very middle of its span, where the search halves it: the turn is
    /// that point.
    #[test]
    fn a_turn_where_the_search_halves_is_kept() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[-1.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 1.0, 0.0]];
        let c = NurbsCurve::new(knots, points, None).unwrap();
        let fine = Fine::new(&c, Point3::ORIGIN, Vec3::Y).unwrap();
        let flat = fine.turns([0.0, 1.0], &mut Budget::new(400)).unwrap();
        assert_eq!(flat, [[0.5, 0.5]]);
    }

    /// The same dip whatever its weights' size is: with all three `2^-940` the slope's coefficients
    /// are some 1e-283, of either sign, and the turn at the middle is not lost (t2's control,
    /// PF8063). With `2^-1000` products underflow, and the whole span is left open.
    #[test]
    fn a_dip_under_tiny_weights_still_turns() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let two_to = |e: i64| f64::from_bits(((1023 + e) as u64) << 52);
        for (weight, want) in [
            (1.0, [0.5, 0.5]),
            (two_to(-940), [0.5, 0.5]),
            (two_to(-1000), [0.0, 1.0]),
        ] {
            let points = vec![[0.0, 0.0, 0.0], [0.5, -1.0, 0.0], [1.0, 0.0, 0.0]];
            let c = NurbsCurve::new(knots.clone(), points, Some(vec![weight; 3])).unwrap();
            let fine = Fine::new(&c, Point3::ORIGIN, Vec3::Y).unwrap();
            let flat = fine.turns([0.0, 1.0], &mut Budget::new(400)).unwrap();
            assert_eq!(flat, [want], "{weight:e}");
        }
    }

    /// A binomial past 2^53 is not the nearest double's: 61 over 30, and one that does not fit is
    /// refused (t2's control, PF8063).
    #[test]
    fn a_binomial_is_exact_or_refused() {
        assert_eq!(choose(61, 30), Some(232_714_176_627_630_544));
        let b = Ball::whole(232_714_176_627_630_544 + 1);
        assert_eq!((b.h, b.l, b.r), (232_714_176_627_630_560.0, -15.0, 0.0));
        assert_eq!(choose(81, 40), None);
    }

    /// At degree 31 the slope's coefficients of a rational height in whole numbers enclose what exact
    /// integers give, `sum C(30, k) C(31, j) (h'_k w_j - h_j w'_k) / C(61, k + j)`.
    #[test]
    fn a_slope_of_degree_31_encloses_its_exact_coefficients() {
        let p = 31;
        let mut knots = vec![0.0; p + 1];
        knots.extend(vec![1.0; p + 1]);
        let w: Vec<i128> = (0..=p).map(|i| [1, 2, 4, 2, 1][i % 5]).collect();
        let y: Vec<i128> = (0..=p).map(|i| [3, -5, 7, 0, -2, 11, -4][i % 7]).collect();
        let h: Vec<i128> = y.iter().zip(&w).map(|(y, w)| y * w).collect();
        let points = y.iter().map(|&y| [0.0, y as f64, 0.0]).collect();
        let weights = w.iter().map(|&w| w as f64).collect();
        let knots = KnotVector::new(p, knots).unwrap();
        let c = NurbsCurve::new(knots, points, Some(weights)).unwrap();
        let fine = Fine::new(&c, Point3::ORIGIN, Vec3::Y).unwrap();
        let slopes = fine.slopes(p, [0.0, 1.0]).unwrap();
        assert_eq!(slopes.len(), 2 * p);
        for (m, got) in slopes.iter().enumerate() {
            let mut want = 0_i128;
            for k in 0..p {
                let Some(j) = m.checked_sub(k).filter(|&j| j <= p) else {
                    continue;
                };
                let ways = i128::from(choose(p - 1, k).unwrap() * choose(p, j).unwrap());
                want += ways * ((h[k + 1] - h[k]) * w[j] - h[j] * (w[k + 1] - w[k]));
            }
            let size = Ball::whole(u64::try_from(want.abs()).unwrap());
            let want = if want < 0 { size.neg() } else { size };
            let all = Ball::whole(choose(2 * p - 1, m).unwrap());
            let off = got.mul(all).add(want.neg());
            assert!(
                (off.h + off.l).abs() <= off.r && off.r <= 1e-25 * all.h,
                "{m}: {off:?}"
            );
        }
    }

    /// A rational curve's turn is its own, not its numerator's: a quarter circle from `(1, 0)` past
    /// its top is highest at the angle of 90 degrees.
    #[test]
    fn a_rational_height_turns_at_its_top() {
        // the half circle's x = (1 - t^2) / (1 + t^2), y = 2 t / (1 + t^2) over [0, 2], top at 1
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 2.0, 2.0, 2.0]).unwrap();
        let points = vec![[1.0, 0.0, 0.0], [1.0, 2.0, 0.0], [-0.6, 0.8, 0.0]];
        let c = NurbsCurve::new(knots, points, Some(vec![1.0, 1.0, 5.0])).unwrap();
        let fine = Fine::new(&c, Point3::ORIGIN, Vec3::Y).unwrap();
        let flat = fine.turns([0.0, 2.0], &mut Budget::new(400)).unwrap();
        let [[a, b]] = flat[..] else {
            panic!("{flat:?}");
        };
        assert!(
            a <= 1.0 + 1e-14 && 1.0 - 1e-14 <= b && b - a <= 1e-11,
            "{a} {b}"
        );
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
