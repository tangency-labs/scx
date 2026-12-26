// Written for solidcorex. Apache-2.0.
//! [`D1`]: a first-order dual number over any [`Trig`] scalar, with its two partials in the
//! base surface's `u` and `v`. An offset reads its base's point and first partials in one
//! evaluation of the base in `D1<T>` (research 77 PK2): the base's own formulas run
//! unchanged, so `T` stays whatever the caller asked for (a point in `f64`, an enclosure in
//! [`Ivl`](scx_num::interval::Ivl), a jet for the fit's partials, a truncated series for
//! exact higher partials), and a `D1` of a `D1` gives the second partials the fold check
//! needs.

use core::ops::{Add, Div, Mul, Neg, Sub};

use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};

/// `v + du e_u + dv e_v` with `e_u^2 = e_u e_v = e_v^2 = 0`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct D1<T> {
    /// The value.
    pub(crate) v: T,
    /// The partial in the base's `u`.
    pub(crate) du: T,
    /// The partial in the base's `v`.
    pub(crate) dv: T,
}

impl<T: Ring> D1<T> {
    /// The base's `u` at `t`: `(t, 1, 0)`.
    pub(crate) fn u(t: T) -> Self {
        Self {
            v: t,
            du: T::lift(1.0),
            dv: T::lift(0.0),
        }
    }

    /// The base's `v` at `t`: `(t, 0, 1)`.
    pub(crate) fn v(t: T) -> Self {
        Self {
            v: t,
            du: T::lift(0.0),
            dv: T::lift(1.0),
        }
    }

    /// `(v, f' du, f' dv)`: the chain rule with `f'` the derivative at the value.
    fn chain(self, value: T, slope: T) -> Self {
        Self {
            v: value,
            du: slope * self.du,
            dv: slope * self.dv,
        }
    }
}

impl<T: Ring> D1<D1<T>> {
    /// `u` and `v` seeded for the second partials: a function read at them holds, in each
    /// component, its value at `v.v`, its first partials at `v.du` and `v.dv`, and its
    /// second at `du.du`, `du.dv` and `dv.dv`.
    pub(crate) fn seed2(u: T, v: T) -> [Self; 2] {
        let (zero, one) = (D1::lift(0.0), D1::lift(1.0));
        [
            Self {
                v: D1::u(u),
                du: one,
                dv: zero,
            },
            Self {
                v: D1::v(v),
                du: zero,
                dv: one,
            },
        ]
    }
}

impl<T: Ring> Add for D1<T> {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            v: self.v + b.v,
            du: self.du + b.du,
            dv: self.dv + b.dv,
        }
    }
}

impl<T: Ring> Sub for D1<T> {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self {
            v: self.v - b.v,
            du: self.du - b.du,
            dv: self.dv - b.dv,
        }
    }
}

impl<T: Ring> Mul for D1<T> {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self {
            v: self.v * b.v,
            du: self.du * b.v + self.v * b.du,
            dv: self.dv * b.v + self.v * b.dv,
        }
    }
}

impl<T: Ring> Div for D1<T> {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        let q = self.v / b.v;
        Self {
            v: q,
            du: (self.du - q * b.du) / b.v,
            dv: (self.dv - q * b.dv) / b.v,
        }
    }
}

impl<T: Ranged> Neg for D1<T> {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            v: -self.v,
            du: -self.du,
            dv: -self.dv,
        }
    }
}

impl<T: Ring> Ring for D1<T> {
    fn lift(d: f64) -> Self {
        Self {
            v: T::lift(d),
            du: T::lift(0.0),
            dv: T::lift(0.0),
        }
    }

    /// The values joined and padded as `T` pads them, the partials joined: a constant
    /// enclosed in `D1<Ivl>` is as wide as in `Ivl`.
    fn join_padded(self, other: Self, pad: f64) -> Self {
        Self {
            v: self.v.join_padded(other.v, pad),
            du: self.du.join_padded(other.du, 0.0),
            dv: self.dv.join_padded(other.dv, 0.0),
        }
    }
}

/// The value's range is the dual's: a piecewise evaluator picks its pieces by it and clips
/// it to each, the partials kept as they are.
impl<T: Ranged> Ranged for D1<T> {
    fn constant_in(x: scx_num::interval::Ivl) -> Option<Self> {
        Some(Self {
            v: T::constant_in(x)?,
            du: T::lift(0.0),
            dv: T::lift(0.0),
        })
    }

    fn ends(self) -> (f64, f64) {
        self.v.ends()
    }

    fn clip(self, lo: f64, hi: f64) -> Self {
        Self {
            v: self.v.clip(lo, hi),
            ..self
        }
    }

    fn join(self, other: Self) -> Self {
        Self {
            v: self.v.join(other.v),
            du: self.du.join(other.du),
            dv: self.dv.join(other.dv),
        }
    }

    fn undefined() -> Self {
        Self {
            v: T::undefined(),
            du: T::undefined(),
            dv: T::undefined(),
        }
    }

    /// `high - low` is a constant: its partials are zero.
    fn gap(right: Self, left: Self, high: f64, low: f64) -> Self {
        Self {
            v: T::gap(right.v, left.v, high, low),
            du: T::lift(0.0),
            dv: T::lift(0.0),
        }
    }

    fn sqr(self) -> Self {
        let two_v = T::lift(2.0) * self.v;
        Self {
            v: self.v.sqr(),
            du: two_v * self.du,
            dv: two_v * self.dv,
        }
    }
}

/// The chain rule on `T`'s functions.
impl<T: Trig> Trig for D1<T> {
    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = self.v.sin_cos();
        (self.chain(s, c), self.chain(c, -s))
    }

    fn sinh_cosh(self) -> (Self, Self) {
        let (s, c) = self.v.sinh_cosh();
        (self.chain(s, c), self.chain(c, s))
    }

    fn sqrt(self) -> Self {
        let s = self.v.sqrt();
        let two_s = T::lift(2.0) * s;
        Self {
            v: s,
            du: self.du / two_s,
            dv: self.dv / two_s,
        }
    }

    /// `atan(x)' = x' / (1 + x^2)`, the value `T`'s own `atan`.
    fn atan(self) -> Self {
        let one = T::lift(1.0);
        self.chain(self.v.atan(), one / (one + self.v.sqr()))
    }

    /// `theta' = (x y' - y x') / (x^2 + y^2)`.
    fn atan2(y: Self, x: Self) -> Self {
        let r2 = x.v.sqr() + y.v.sqr();
        Self {
            v: T::atan2(y.v, x.v),
            du: (x.v * y.du - y.v * x.du) / r2,
            dv: (x.v * y.dv - y.v * x.dv) / r2,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::interval::Ivl;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * (1.0 + b.abs())
    }

    /// `atan` carries its partials (PF1728): `x' / (1 + x^2)` in `D1<f64>`, the second
    /// partial `-2 x x'^2 / (1 + x^2)^2` in `D1<D1<f64>>`, and in `D1<Ivl>` over an
    /// interval an enclosure of the slope at its points, not the zero of lifted ends.
    #[test]
    fn atan_carries_its_partials() {
        for x in [-3.0, -0.4, 0.0, 0.7, 12.0] {
            let a = D1::u(x).atan();
            assert_eq!(a.v.to_bits(), scx_num::fmath::atan(x).to_bits());
            assert!(
                close(a.du, 1.0 / (1.0 + x * x)) && a.dv == 0.0,
                "{x}: {a:?}"
            );
            let one = D1::lift(1.0);
            let b = D1 {
                v: D1::u(x),
                du: one,
                dv: D1::lift(0.0),
            }
            .atan();
            let w = 1.0 + x * x;
            assert!(close(b.du.du, -2.0 * x / (w * w)), "{x}: {b:?}");
        }
        let (lo, hi) = (0.2, 1.4);
        let a = D1::u(Ivl::new(lo, hi)).atan();
        for k in 0..=16 {
            let x = (lo + (hi - lo) * f64::from(k) / 16.0).min(hi);
            let d = 1.0 / (1.0 + x * x);
            assert!(a.du.lo <= d && d <= a.du.hi, "{x}: {:?}", a.du);
            let v = scx_num::fmath::atan(x);
            assert!(a.v.lo <= v && v <= a.v.hi, "{x}: {:?}", a.v);
        }
    }

    /// A constant padded in `D1<Ivl>` is as wide as in `Ivl` (the screw's `2 pi`).
    #[test]
    fn join_padded_pads_the_value() {
        let t = core::f64::consts::TAU;
        let d = D1::<Ivl>::lift(t).join_padded(D1::lift(t), t * f64::EPSILON);
        assert_eq!(
            d.v,
            Ivl::from(t).join_padded(Ivl::from(t), t * f64::EPSILON)
        );
        assert!(d.v.lo < t && t < d.v.hi);
        for z in [d.du, d.dv] {
            assert!(z.lo <= 0.0 && 0.0 <= z.hi && z.hi - z.lo <= 1e-290, "{z:?}");
        }
    }

    #[test]
    fn partials_match_closed_forms() {
        let (x, y) = (0.3, 0.7);
        let (u, v) = (D1::u(x), D1::v(y));
        // f = sin(u) v^2 + sqrt(u + v) - atan2(v, u) + cosh(u v)
        let (s, _) = u.sin_cos();
        let (_, ch) = (u * v).sinh_cosh();
        let f = s * v.sqr() + (u + v).sqrt() - D1::atan2(v, u) + ch / D1::lift(1.0);
        let (sx, cx) = Trig::sin_cos(x);
        let (sh, _) = Trig::sinh_cosh(x * y);
        let fu = cx * y * y + 0.5 / (x + y).sqrt() + y / (x * x + y * y) + sh * y;
        let fv = sx * 2.0 * y + 0.5 / (x + y).sqrt() - x / (x * x + y * y) + sh * x;
        assert!(close(f.du, fu), "{} {fu}", f.du);
        assert!(close(f.dv, fv), "{} {fv}", f.dv);
    }

    #[test]
    fn nested_duals_give_second_partials_and_intervals_enclose() {
        // f = u^2 v^3: f_uv = 6 u v^2.
        let (x, y) = (Ivl::new(0.4, 0.5), Ivl::new(1.0, 1.25));
        let u = D1 {
            v: D1::u(x),
            du: D1::lift(1.0),
            dv: D1::lift(0.0),
        };
        let v = D1 {
            v: D1::v(y),
            du: D1::lift(0.0),
            dv: D1::lift(1.0),
        };
        let f = u.sqr() * v * v * v;
        let fuv = f.du.dv;
        for (a, b) in [(0.4, 1.0), (0.5, 1.25), (0.45, 1.1)] {
            let want = 6.0 * a * b * b;
            assert!(fuv.lo <= want && want <= fuv.hi);
        }
        assert_eq!(
            D1::<Ivl>::gap(D1::u(x), D1::u(x), 2.0, 1.0).du,
            Ivl::from(0.0)
        );
    }
}
