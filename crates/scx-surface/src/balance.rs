// Written for solidcorex. Apache-2.0.
//! The Mobius reparametrisation that levels a rational patch's weights (row `PF1835`).
//!
//! Scaling the homogeneous control point `(i, j)` of a rational Bezier patch of degrees
//! `(p, q)` by `a^i b^j` (`a, b > 0`) leaves its image unchanged: along `u` the patch at `t`
//! is the original at `s = a t / (1 - t + a t)`, since
//! `B_i^p(s) = a^i B_i^p(t) / (1 - t + a t)^p`, and the factor cancels in the quotient by the
//! weight (likewise along `v`). The ends `t = 0` and `1` stay where they were, and the sense
//! is kept. A direction of a B-spline surface with no inner knot is one Bezier span, so the
//! same scaling of its whole net is the same surface, on the same knots.
//!
//! A net whose weights fall steeply along a direction (a pace crushed toward one end, as
//! scaling the ends' weights by `sqrt(R)` and `1 / sqrt(R)` makes it) has a weight form whose
//! coefficients span many orders of magnitude. A bound read from the coefficients
//! ([`crate::certificate`]'s, each error sized by the form's largest) then divides an error
//! sized by the largest weight by the smallest, and halving closes it only slowly; samples
//! taken at even parameters all fall by the heavy end, and the derivatives there cancel.
//! Taking `a` and `b` as powers of two that bring the weights at the two ends level, the
//! scaling is exact in floating point (checked, value by value), so the same surface is read
//! with a level weight form. No tolerance is involved: the image is the same, bit for bit in
//! every control point.

use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::ParamAxis;

/// The exponents `(k_u, k_v)`: control point `(i, j)` scaled by `2^(k_u i + k_v j)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Balance {
    ku: i32,
    kv: i32,
}

/// The binary exponent of a positive normal double; `None` for anything else.
fn exponent(w: f64) -> Option<i32> {
    if !(w.is_normal() && w > 0.0) {
        return None;
    }
    // The biased exponent field: 11 bits, so the conversion is lossless.
    let biased = i32::try_from((w.to_bits() >> 52) & 0x7ff).ok()?;
    Some(biased - 1023)
}

/// `2^k` exactly, for `k` within the normal exponents.
fn pow2(k: i32) -> Option<f64> {
    let biased = u64::try_from(k.checked_add(1023)?)
        .ok()
        .filter(|b| (1..=2046).contains(b))?;
    Some(f64::from_bits(biased << 52))
}

/// `x 2^k` where that is exact (its round trip gives `x` back): `None` where it over- or
/// underflows.
pub(crate) fn scaled(x: f64, k: i32) -> Option<f64> {
    if k == 0 || x == 0.0 {
        return Some(x);
    }
    let (up, down) = (pow2(k)?, pow2(k.checked_neg()?)?);
    let y = x * up;
    (y.is_finite() && y * down == x).then_some(y)
}

/// `a / b` for `b > 0`, to the nearest integer, a half away from zero.
fn nearest(a: i64, b: i64) -> Option<i32> {
    if b <= 0 {
        return None;
    }
    let q = (2 * a.abs() + b) / (2 * b);
    i32::try_from(q * a.signum()).ok()
}

impl Balance {
    /// The balance of a net of `rows x cols` weights `w(i, j)` (row `i` along `u`): along
    /// each direction `may` allows (`[u, v]`) whose net has more than one line, the power of
    /// two per step that brings the mean binary exponent of the weights along the first
    /// line to that along the last, to the nearest step. `None` where both are `0` (the net
    /// is level already and is left as it is) or a weight is not a positive normal double.
    pub(crate) fn of(
        (rows, cols): (usize, usize),
        may: [bool; 2],
        w: impl Fn(usize, usize) -> Option<f64>,
    ) -> Option<Self> {
        let e = |i: usize, j: usize| exponent(w(i, j)?).map(i64::from);
        let (du, dv) = (rows.checked_sub(1)?, cols.checked_sub(1)?);
        // The fall along a direction, summed over its lines; per step it is the fall over
        // `lines x steps`.
        let fall = |lines: usize, steps: usize, at: &dyn Fn(usize, usize) -> Option<i64>| {
            if steps == 0 {
                return Some(0);
            }
            let mut sum = 0_i64;
            for l in 0..lines {
                sum += at(l, 0)? - at(l, steps)?;
            }
            nearest(sum, i64::try_from(lines).ok()? * i64::try_from(steps).ok()?)
        };
        let ku = if may[0] {
            fall(cols, du, &|l, k| e(k, l))?
        } else {
            0
        };
        let kv = if may[1] {
            fall(rows, dv, &|l, k| e(l, k))?
        } else {
            0
        };
        (ku != 0 || kv != 0).then_some(Self { ku, kv })
    }

    /// The exponent control point `(i, j)` is scaled by.
    pub(crate) fn at(self, i: usize, j: usize) -> Option<i32> {
        self.ku
            .checked_mul(i32::try_from(i).ok()?)?
            .checked_add(self.kv.checked_mul(i32::try_from(j).ok()?)?)
    }

    /// The parameter along `axis` of the original patch at the parameter `t` of the balanced one,
    /// both on `[lo, hi]`, enclosed: `s = a x / (1 - x + a x)`, `x` the fraction `t` is at. `None`
    /// where `a` is no normal double.
    pub(crate) fn back(self, axis: ParamAxis, t: f64, [lo, hi]: [f64; 2]) -> Option<Ivl> {
        Self::mapped(self.step(axis), t, [lo, hi])
    }

    /// [`Balance::back`]'s inverse: the balanced patch's parameter at the original one's `s`.
    pub(crate) fn level(self, axis: ParamAxis, s: f64, [lo, hi]: [f64; 2]) -> Option<Ivl> {
        Self::mapped(self.step(axis).checked_neg()?, s, [lo, hi])
    }

    fn step(self, axis: ParamAxis) -> i32 {
        match axis {
            ParamAxis::U => self.ku,
            ParamAxis::V => self.kv,
        }
    }

    /// `lo + (hi - lo) a x / (1 - x + a x)`, `a = 2^k`, `x = (t - lo) / (hi - lo)`.
    fn mapped(k: i32, t: f64, [lo, hi]: [f64; 2]) -> Option<Ivl> {
        if k == 0 {
            return Some(Ivl::from(t));
        }
        let (t, lo, hi) = (Ivl::from(t), Ivl::from(lo), Ivl::from(hi));
        // over the length: `a (t - lo) / ((hi - t) + a (t - lo))`
        let on = Ivl::from(pow2(k)?) * (t - lo);
        let s = lo + (hi - lo) * (on / ((hi - t) + on));
        s.is_finite().then_some(s)
    }

    /// The parameter of the original patch on `[lo, hi]` at the fraction `t` of the balanced
    /// one (each coordinate in `[0, 1]`): `s = a t / (1 - t + a t)` along each direction, the
    /// ends exact.
    pub(crate) fn param(self, t: Point2, lo: Point2, hi: Point2) -> Point2 {
        let along = |k: i32, t: f64, lo: f64, hi: f64| {
            let s = if t <= 0.0 {
                0.0
            } else if t >= 1.0 {
                1.0
            } else {
                // `k` is within the normal exponents (the net scaled exactly by it).
                let at = pow2(k).map_or(t, |a| a * t);
                at / ((1.0 - t) + at)
            };
            if s >= 1.0 { hi } else { lo + s * (hi - lo) }
        };
        Point2::new(
            along(self.ku, t.x, lo.x, hi.x),
            along(self.kv, t.y, lo.y, hi.y),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn of(w: &[f64], shape: (usize, usize)) -> Option<Balance> {
        Balance::of(shape, [true; 2], |i, j| w.get(i * shape.1 + j).copied())
    }

    #[test]
    fn a_level_net_is_left_alone() {
        // a quarter circle's weights along u, two lines along v
        let s = std::f64::consts::FRAC_1_SQRT_2;
        assert_eq!(of(&[1.0, 1.0, s, s, 1.0, 1.0], (3, 2)), None);
    }

    #[test]
    fn a_crushed_pace_is_levelled_exactly() {
        // `v = 0` heavy by 2^20, `v = 1` light by 2^-20: `k_v = 40`
        let (h, l) = (pow2(20).unwrap(), pow2(-20).unwrap());
        let b = of(&[h, l, h, l], (2, 2)).unwrap();
        assert_eq!(b, Balance { ku: 0, kv: 40 });
        assert_eq!(scaled(l, b.at(1, 1).unwrap()), Some(h));
        // the ends stay; the middle of the balanced patch is by the crushed end
        let (lo, hi) = (Point2::new(0.0, 0.0), Point2::new(1.0, 10.0));
        assert_eq!(b.param(Point2::new(0.0, 0.0), lo, hi), lo);
        assert_eq!(b.param(Point2::new(1.0, 1.0), lo, hi), hi);
        let mid = b.param(Point2::new(0.5, 0.5), lo, hi);
        assert_eq!(mid.x, 0.5);
        assert!(mid.y > 10.0 * (1.0 - 1e-11) && mid.y < 10.0, "{mid:?}");
        // only where allowed
        assert_eq!(
            Balance::of((2, 2), [true, false], |i, j| [h, l, h, l]
                .get(i * 2 + j)
                .copied()),
            None
        );
    }

    #[test]
    fn a_scaling_past_the_doubles_is_refused() {
        assert_eq!(scaled(f64::MAX / 4.0, 60), None);
        assert_eq!(scaled(f64::MIN_POSITIVE * (1.0 + f64::EPSILON), -1), None);
        assert_eq!(scaled(3.0, -2), Some(0.75));
    }
}
