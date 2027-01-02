// Written for solidcorex. Apache-2.0.
//! One direction of the pin's NURBS-compatible uv (research 63 D13): how a NURB parameter
//! maps to an angle and back, and the angle's cosine and sine with their derivatives.
//!
//! The pin builds every angle direction of its canonical analytic NURBs from quarter arcs
//! (research 64 §2): standard-form rational quadratics with end weights 1 and middle weight
//! `cos(pi/4)`, one knot span per arc, all spans the same length in the parameter. A full turn
//! is four arcs from the frame's `x`; the sphere's latitude is two arcs from the south pole.
//!
//! On the arc of span `k` (parameters `[k L, (k + 1) L]`), with `m_k` the parameter of its
//! middle, `a = 2 tan(pi/8) / L` and `tau = a (t - m_k)`, the angle from the arc's middle is
//! `psi = 2 atan(tau)`, so
//!
//! ```text
//! cos psi = (1 - tau^2) / (1 + tau^2),   sin psi = 2 tau / (1 + tau^2)
//! ```
//!
//! which is the rational quadratic arc itself. Only ring operations are used, so the same code
//! evaluates in `f64`, intervals and Taylor models. In complex form
//! `e^{i psi} = 2 q - 1` with `q = 1 / (1 - i tau)`, whose `n`-th derivative in `t` is
//! `2 n! (i a)^n q^{n + 1}`: the jets come from powers of `q`, with no trigonometry.

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4};

use scx_num::expansion::Expansion;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO;
use scx_num::ring::Ring;
use scx_num::trig::Ranged as _;
use scx_num::trig::Trig;
use scx_nurbs::Approach;

use crate::error::{CurveError, Degenerate, Part};

/// `tan(pi/8) = sqrt(2) - 1`, correctly rounded.
const TAN_PI_8: f64 = 0.414_213_562_373_095_05;

/// How many ulps (of the larger of an end's magnitude and the turn) a range may run past a
/// whole turn, or past a break, and still be the turn or end on the break: a face's uv range
/// converted from angles runs a few ulps past at each end (row PF1062: 8.5 past a cylinder's
/// turn). As the general intersector's rim reading (`RIM_ULPS` in scx-ssi's zeros), which
/// takes an extent this near a period for the whole turn.
const TURN_ULPS: f64 = 64.0;

/// The most of one arc's length that the rounding of far points ([`Arcs::point_slack`]) may
/// take past a turn or a break. Past a break the arc before it runs on to the end's own point
/// ([`Arcs::run_on_angle`]). The next arc's formula (the one `cos_sin`, and so the surface's
/// own point, reads there) leaves the break at the same rate, so the two differ only by their
/// curvature in the parameter: `0.336 d^2 / r` at an overrun `d`, that is `0.53 (d / span) d`.
/// At this cap that is `5.3e-4 d`, under `0.034` ulps of the points' coordinates (`d` is at
/// most 64 of them), and the merged arc's weights stay above `0.828`. The gap reaches one ulp
/// near `3e-2` of a quarter (domain-review-2). Uncapped, a cylinder r `1e-6` at `1e8` (64 ulps
/// of the coordinates most of a quarter) merged a sliver of 0.4 rad, 0.47 r off, or turned a
/// weight negative (domain-review-1, which saw the merge stay at the coordinates' rounding up
/// to about a thousandth of a quarter). A rounding larger than this against the arc is not a
/// rounding of it: the box is refused, or opens its own span, as without the points' scale.
const NEAR_ARC_PART: f64 = 1e-3;

/// The cosine and sine of each arc's middle angle, for the four arcs of a turn from angle 0.
const TURN_MIDS: [(f64, f64); 4] = [
    (FRAC_1_SQRT_2, FRAC_1_SQRT_2),
    (-FRAC_1_SQRT_2, FRAC_1_SQRT_2),
    (-FRAC_1_SQRT_2, -FRAC_1_SQRT_2),
    (FRAC_1_SQRT_2, -FRAC_1_SQRT_2),
];

/// The same for the two arcs of a half turn from `-pi/2` (the sphere's latitude).
const HALF_MIDS: [(f64, f64); 2] = [
    (FRAC_1_SQRT_2, -FRAC_1_SQRT_2),
    (FRAC_1_SQRT_2, FRAC_1_SQRT_2),
];

/// Which arcs a direction has.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Sweep {
    /// Four arcs from angle 0, repeating every turn.
    Turn,
    /// Two arcs from `-pi/2` to `pi/2`; past the ends, the end arc's formula continues.
    Half,
    /// One arc of any extent, whose formula is the only one: the angle is measured from
    /// the arc's middle and the parameter, relative to the middle's, is
    /// `(span / (2 tan(pi/8))) tan(angle / 2)` (the `span` of the [`Arcs`] is the equivalent
    /// quarter arc's, see [`Arcs::mobius`]), finite while the angle is within `pi` of the
    /// middle. A standard-form rational quadratic conic arc of any extent is this map; the
    /// kind that holds it adds the parameter of the arc's middle.
    Mobius,
}

/// An angle direction: quarter arcs each `span` long in the parameter.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Arcs {
    span: f64,
    sweep: Sweep,
}

/// The arc a parameter is evaluated on: its span index `k` (not reduced by the period, so
/// `k L` is the span's start) and its place `q` among the arcs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Piece {
    k: i64,
    q: usize,
}

/// The spans of a net over a range ([`Arcs::ends_past`]).
#[derive(Clone, Copy, Debug)]
struct Ends {
    first: i64,
    last: i64,
    /// How far the first and the last span's arcs run on past their breaks.
    past: [f64; 2],
}

/// The cosine and sine of an angle and their first `D` derivatives in the parameter.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ArcTrig<const D: usize> {
    /// `(cos phi, sin phi)`.
    pub value: (f64, f64),
    /// `(d^n cos phi / dt^n, d^n sin phi / dt^n)` for `n = 1..=D`.
    pub derivs: [(f64, f64); D],
}

impl<const D: usize> ArcTrig<D> {
    /// The `n`-th derivative pair, the value at `n = 0`.
    pub fn nth(&self, n: usize) -> (f64, f64) {
        match n.checked_sub(1) {
            None => self.value,
            Some(i) => self.derivs.get(i).copied().unwrap_or((0.0, 0.0)),
        }
    }
}

impl Arcs {
    /// A full turn over `[0, period]` (`period` finite and above zero, checked by the kind).
    pub const fn turn(period: f64) -> Self {
        Self {
            span: period / 4.0,
            sweep: Sweep::Turn,
        }
    }

    /// A full turn over `[0, period]`, checked: [`Arcs::turn`] for a kind's own period, this
    /// for one read back from a record. The turn's [`Arcs::length`] is `period` again, to
    /// the bit (`period / 4` and `4 span` are exact for a period this large).
    ///
    /// # Errors
    ///
    /// [`CurveError::NotFinite`] ([`Part::Period`]) for a period that is not finite;
    /// [`Degenerate::Period`] for one not above [`EFF_ZERO`].
    pub fn try_turn(period: f64) -> crate::Result<Self> {
        if !period.is_finite() {
            return Err(CurveError::NotFinite(Part::Period));
        }
        if period <= EFF_ZERO {
            return Err(CurveError::Degenerate(Degenerate::Period { period }));
        }
        Ok(Self::turn(period))
    }

    /// One arc of any extent `E` over `[lo, hi]` of the parameter, the angle measured from
    /// its middle: the standard-form rational quadratic `(P0, P1, P2)` with weights
    /// `(1, cos(E/2), 1)`, whose angle `psi` from the middle has `tan(psi / 2) =
    /// (2 u - 1) tan(E / 4)` at `u = (t - lo) / (hi - lo)`, so the parameter is
    /// `(lo + hi) / 2` plus `(span / (2 tan(pi/8))) tan(psi / 2)` with
    /// `span = (hi - lo) tan(pi/8) / tan(E / 4)`: the length of the quarter arc this map
    /// would be if it were one (so the map shares the quarter arcs' rate, the same code).
    /// The map is the offset from the middle's parameter, which the kind that holds the arc
    /// adds ([`AngleLine2::on_arc`](crate::AngleLine2::on_arc)).
    ///
    /// # Errors
    ///
    /// [`CurveError::NotFinite`] ([`Part::Period`]) for a `span` that is not finite;
    /// [`Degenerate::Period`] for one not above [`EFF_ZERO`].
    pub fn mobius(span: f64) -> crate::Result<Self> {
        if !span.is_finite() {
            return Err(CurveError::NotFinite(Part::Period));
        }
        if span <= EFF_ZERO {
            return Err(CurveError::Degenerate(Degenerate::Period { period: span }));
        }
        Ok(Self {
            span,
            sweep: Sweep::Mobius,
        })
    }

    /// The span of a single arc ([`Arcs::mobius`]), else `None`.
    #[must_use]
    pub const fn mobius_span(self) -> Option<f64> {
        match self.sweep {
            Sweep::Mobius => Some(self.span),
            Sweep::Turn | Sweep::Half => None,
        }
    }

    /// The angle, in quarter turns, of the break at the parameter `at`; `None` where `at` is not one to
    /// the bit, and for a single arc. A turn has one at every multiple of its span, a half turn at its two
    /// ends and its middle alone: past them the end arc's own formula runs on, and a multiple of the span is
    /// no multiple of a quarter turn there. (Exact: a break under `2^20` spans out is a small multiple.)
    pub(crate) fn break_quarters(self, at: f64) -> Option<f64> {
        if self.is_mobius() {
            return None;
        }
        let k = (at / self.span).round();
        let on = k.abs() < 1_048_576.0
            && Expansion::of(k)
                .mul(&Expansion::of(self.span))
                .sub(&Expansion::of(at))
                .sign()
                == 0;
        match self.sweep {
            Sweep::Turn if on => Some(k),
            Sweep::Half if on && (0.0..=2.0).contains(&k) => Some(k - 1.0),
            _ => None,
        }
    }

    /// Whether this is a single arc of any extent ([`Arcs::mobius`]).
    #[must_use]
    #[inline]
    pub const fn is_mobius(self) -> bool {
        matches!(self.sweep, Sweep::Mobius)
    }

    /// The latitude, `[-pi/2, pi/2]` over `[0, 1]`.
    pub const fn half() -> Self {
        Self {
            span: 0.5,
            sweep: Sweep::Half,
        }
    }

    /// The arcs of this direction.
    #[inline]
    const fn count(self) -> usize {
        match self.sweep {
            Sweep::Turn => 4,
            Sweep::Half => 2,
            Sweep::Mobius => 1,
        }
    }

    /// The angle at parameter 0.
    #[inline]
    const fn start(self) -> f64 {
        match self.sweep {
            Sweep::Turn | Sweep::Mobius => 0.0,
            Sweep::Half => -FRAC_PI_2,
        }
    }

    /// The angle at the middle of span `k`, where its `psi` is zero.
    #[inline]
    fn mid_angle(self, k: i64) -> f64 {
        match self.sweep {
            Sweep::Mobius => 0.0,
            Sweep::Turn | Sweep::Half => self.start() + k as f64 * FRAC_PI_2 + FRAC_PI_4,
        }
    }

    /// The parameter at the middle of span `k`.
    #[inline]
    fn mid_param(self, k: i64) -> f64 {
        match self.sweep {
            Sweep::Mobius => 0.0,
            Sweep::Turn | Sweep::Half => (k as f64 + 0.5) * self.span,
        }
    }

    /// The arc that `t` is on, from `side` at a break (research 63 X5).
    pub fn piece(self, t: f64, side: Approach) -> Piece {
        let x = (t / self.span).floor();
        // `t / L` rounds; step the index so that `k L <= t < (k + 1) L` holds as computed.
        let mut k = if x.is_finite() { x as i64 } else { 0 };
        if t < self.start_of(k) {
            k = k.saturating_sub(1);
        } else if t >= self.start_of(k.saturating_add(1)) {
            k = k.saturating_add(1);
        }
        if side == Approach::Below && t == self.start_of(k) {
            k = k.saturating_sub(1);
        }
        let n = self.count() as i64;
        match self.sweep {
            Sweep::Turn => Piece {
                k,
                q: usize::try_from(k.rem_euclid(n)).unwrap_or(0),
            },
            Sweep::Half => {
                let k = k.clamp(0, n - 1);
                Piece {
                    k,
                    q: usize::try_from(k).unwrap_or(0),
                }
            }
            Sweep::Mobius => Piece { k: 0, q: 0 },
        }
    }

    /// The parameter where span `k` starts.
    #[inline]
    fn start_of(self, k: i64) -> f64 {
        k as f64 * self.span
    }

    /// `(cos, sin)` of arc `q`'s middle angle.
    fn mid(self, q: usize) -> (f64, f64) {
        let table: &[(f64, f64)] = match self.sweep {
            Sweep::Turn => &TURN_MIDS,
            Sweep::Half => &HALF_MIDS,
            Sweep::Mobius => return (1.0, 0.0),
        };
        table.get(q).copied().unwrap_or((1.0, 0.0))
    }

    /// `a = 2 tan(pi/8) / L`, the rate of `tau` in `t`.
    #[inline]
    fn rate(self) -> f64 {
        2.0 * TAN_PI_8 / self.span
    }

    /// Prove `tan(angle/2) / rate <= room` for a single arc, with
    /// `-1 <= angle <= 1`. On this branch the map is increasing.
    pub(crate) fn mobius_within(self, angle: &Expansion, room: &Expansion) -> bool {
        if room.sign() < 0 {
            return false;
        }
        if angle.sign() <= 0 {
            return true;
        }
        // 0 < x <= 1/2. The alternating terms decrease, so sin through x^13
        // ends high and cos through x^14 ends low (and positive). Scale both
        // by 14! to compare the quotient without division. All factorial
        // ratios are integers <= 14!, hence exact doubles.
        let x = angle.mul(&Expansion::of(0.5));
        let xx = x.mul(&x);
        let series = |n: u32| {
            let mut value = Expansion::of(1.0);
            let mut factor = 1.0;
            for k in (2..=n).rev().step_by(2) {
                factor *= f64::from(k * (k - 1));
                value = Expansion::of(factor).sub(&xx.mul(&value));
            }
            value
        };
        let num = series(13).mul(&x).mul(&Expansion::of(14.0));
        let rhs = series(14).mul(room);
        // Check both the evaluator's lifted rate and the defining formula.
        // TAN_PI_8 rounds down, so the second comparison is conservative.
        num.sub(&rhs.mul(&Expansion::of(self.rate()))).sign() <= 0
            && num
                .mul(&Expansion::of(self.span))
                .sub(&rhs.mul(&Expansion::of(2.0 * TAN_PI_8)))
                .sign()
                <= 0
    }

    /// `tau` at `t` on `piece`, in any ring.
    fn tau<T: Ring>(self, t: T, piece: Piece) -> T {
        let mid = self.mid_param(piece.k);
        (t - T::lift(mid)) * T::lift(self.rate())
    }

    /// `(cos phi, sin phi)` at `t` with the formula of `piece`, in any ring.
    ///
    /// For a range `t` that lies on the arc of `piece`, each of the two is monotone in `t`
    /// (a quarter arc of the circle), so the range is the hull of the formula at the two
    /// ends, tight to rounding where the formula's interval form (with `tau` in the numerator
    /// and the denominator) is 20 percent loose. The formula's constants are rounded, which
    /// can put its turning point inside the arc by a few ulps of its argument, a second-order
    /// excess far below the `8 eps` the hull is widened by.
    pub fn cos_sin<T: Ring>(self, t: T, piece: Piece) -> (T, T) {
        // (The single arc's `psi` passes zero, so its cosine is not monotone: no hull.)
        if let Some((lo, hi)) = t.range_ends()
            && !self.is_mobius()
            && lo <= hi
            && self.start_of(piece.k) <= lo
            && hi <= self.start_of(piece.k.saturating_add(1))
        {
            let (a, b) = (
                self.cos_sin_at(T::lift(lo), piece),
                self.cos_sin_at(T::lift(hi), piece),
            );
            let pad = 8.0 * f64::EPSILON;
            return (a.0.join_padded(b.0, pad), a.1.join_padded(b.1, pad));
        }
        self.cos_sin_at(t, piece)
    }

    /// The formula of `piece` at `t`.
    fn cos_sin_at<T: Ring>(self, t: T, piece: Piece) -> (T, T) {
        let tau = self.tau(t, piece);
        let one = T::lift(1.0);
        let tt = tau * tau;
        let d = one + tt;
        let (c, s) = (one - tt).div_pair(tau + tau, d);
        let (cm, sm) = self.mid(piece.q);
        let (cm, sm) = (T::lift(cm), T::lift(sm));
        (cm * c - sm * s, sm * c + cm * s)
    }

    /// The Taylor coefficients of `(cos phi, sin phi)` in the parameter to order `W - 1` with
    /// the formula of `piece`, each enclosed over the range `t`: at every point of `t` the
    /// `n`-th holds the `n`-th derivative there over `n!`.
    ///
    /// With `q = 1 / (1 - i tau)`, `cos psi + i sin psi = 2 q - 1` and its `n`-th coefficient
    /// is `2 (i a)^n q^(n + 1)`, `a` the rate of `tau` ([`Self::trig`]'s recurrence without the
    /// factorials). `q`'s parts `1 / (1 + tau^2)` and `tau / (1 + tau^2)` are read tight: the
    /// first in `tau^2` alone, the second at the range's two ends where it is monotone
    /// (`|tau| <= 1`; on an arc it is at most `tan(pi/8)`).
    ///
    /// perf: a product of two complex numbers for each order, where [`Self::cos_sin`] over a
    /// jet's scalar divides one series by another (PF8349: that was most of what a drafted
    /// ellipse wall's certified fit read of its generator).
    pub fn cos_sin_taylor<const W: usize>(self, t: Ivl, piece: Piece) -> [(Ivl, Ivl); W] {
        let one = Ivl::from(1.0);
        let tau = self.tau(t, piece);
        let over = |tau: Ivl| tau / (one + tau.sqr());
        let im = if tau.lo >= -1.0 && tau.hi <= 1.0 {
            over(Ivl::from(tau.lo)).hull(over(Ivl::from(tau.hi)))
        } else {
            over(tau)
        };
        let q = (one / (one + tau.sqr()), im);
        let a = Ivl::from(self.rate());
        let (cm, sm) = self.mid(piece.q);
        let (cm, sm) = (Ivl::from(cm), Ivl::from(sm));
        let two = Ivl::from(2.0);
        let mut c = (two * q.0, two * q.1);
        core::array::from_fn(|n| {
            if n == 0 {
                return self.cos_sin(t, piece);
            }
            let ic = (-(c.1 * a), c.0 * a);
            c = (ic.0 * q.0 - ic.1 * q.1, ic.0 * q.1 + ic.1 * q.0);
            (cm * c.0 - sm * c.1, sm * c.0 + cm * c.1)
        })
    }

    /// `(cos phi, sin phi)` and `D` derivatives at `t`, on the arc `side` picks at a break.
    pub fn trig<const D: usize>(self, t: f64, side: Approach) -> ArcTrig<D> {
        let piece = self.piece(t, side);
        let tau = self.tau(t, piece);
        let a = self.rate();
        // q = 1 / (1 - i tau) = (1 + i tau) / (1 + tau^2)
        let d = 1.0 + tau * tau;
        let q = (1.0 / d, tau / d);
        let (cm, sm) = self.mid(piece.q);
        let rot = |(re, im): (f64, f64)| (cm * re - sm * im, sm * re + cm * im);
        let value = rot((2.0 * q.0 - 1.0, 2.0 * q.1));
        let mut derivs = [(0.0, 0.0); D];
        // c_n = 2 n! (i a)^n q^(n + 1), built up as c_n = c_(n-1) * n * (i a) * q.
        let mut c = (2.0 * q.0, 2.0 * q.1);
        for (n, out) in derivs.iter_mut().enumerate() {
            let f = (n + 1) as f64 * a;
            // times i f
            let ic = (-c.1 * f, c.0 * f);
            c = (ic.0 * q.0 - ic.1 * q.1, ic.0 * q.1 + ic.1 * q.0);
            *out = rot(c);
        }
        ArcTrig { value, derivs }
    }

    /// The angle (radians) at parameter `t`, continuous across breaks and turns.
    pub fn angle(self, t: f64) -> f64 {
        let piece = self.piece(t, Approach::Above);
        let tau = self.tau(t, piece);
        self.mid_angle(piece.k) + 2.0 * fmath::atan(tau)
    }

    /// The parameter at angle `phi` (radians): on the turn the one in the turn's copy of
    /// the parameter line that holds `phi`, on the half turn the end arcs' formulas past the
    /// ends (finite while `phi` is within `3 pi/4` past them).
    pub fn parameter(self, phi: f64) -> f64 {
        if self.is_mobius() {
            return self.mid_param(0) + fmath::tan(0.5 * phi) / self.rate();
        }
        let rel = phi - self.start();
        let x = (rel / FRAC_PI_2).floor();
        let mut k = if x.is_finite() { x as i64 } else { 0 };
        if self.sweep == Sweep::Half {
            k = k.clamp(0, 1);
        }
        let psi = rel - (k as f64 * FRAC_PI_2 + FRAC_PI_4);
        let tau = fmath::tan(0.5 * psi);
        (k as f64 + 0.5) * self.span + tau / self.rate()
    }

    /// The parameter whose `(cos phi, sin phi)` points along `(x, y)`, with no
    /// transcendental function: in `[0, 4 L)` on the turn, and in `[0, 1]` on the half turn
    /// for `x >= 0` (a direction with `x < 0` is past the half turn's ends and gets an end).
    ///
    /// The arc is read from the signs, `(x, y)` is turned back by the arc's middle angle to
    /// `(x', y')`, and `tau = tan(psi / 2) = y' / (|(x, y)| + x')` (with `|psi| <= pi/4`, the
    /// denominator is at least `(1 + cos(pi/4)) |(x, y)|`, so no cancellation). A direction
    /// along an axis gets its break exactly. `(0, 0)` gives the start; a NaN, a NaN.
    #[must_use]
    pub fn of_direction(self, x: f64, y: f64) -> f64 {
        let period = self.span * self.count() as f64;
        let q: usize = match self.sweep {
            Sweep::Turn => {
                if y == 0.0 {
                    return if x < 0.0 { 2.0 * self.span } else { 0.0 };
                }
                if x == 0.0 {
                    return if y > 0.0 { self.span } else { 3.0 * self.span };
                }
                match (x > 0.0, y > 0.0) {
                    (true, true) => 0,
                    (false, true) => 1,
                    (false, false) => 2,
                    (true, false) => 3,
                }
            }
            Sweep::Half => {
                if y == 0.0 && x >= 0.0 {
                    return 0.5;
                }
                if x <= 0.0 {
                    return if y < 0.0 { 0.0 } else { 1.0 };
                }
                usize::from(y > 0.0)
            }
            // The one formula, for every direction short of the opposite of the middle's.
            Sweep::Mobius => {
                let r = (x * x + y * y).sqrt();
                return y / (r + x) / self.rate();
            }
        };
        let (cm, sm) = self.mid(q);
        let (xr, yr) = (cm * x + sm * y, cm * y - sm * x);
        let r = (x * x + y * y).sqrt();
        let tau = yr / (r + xr);
        let t = (q as f64 + 0.5) * self.span + tau / self.rate();
        // Rounding may step an ulp past the arc's ends; the turn wraps, the half clamps.
        if t < 0.0 {
            0.0
        } else if t >= period {
            if self.sweep == Sweep::Turn {
                0.0
            } else {
                period
            }
        } else {
            t + 0.0
        }
    }

    /// The span index of the arc that angle `phi` is on, as [`Self::parameter`] picks it,
    /// from `side` at a break.
    fn arc_of_angle(self, phi: f64, side: Approach) -> i64 {
        let rel = phi - self.start();
        let x = (rel / FRAC_PI_2).floor();
        let mut k = if x.is_finite() { x as i64 } else { 0 };
        if side == Approach::Below && rel == k as f64 * FRAC_PI_2 {
            k = k.saturating_sub(1);
        }
        if self.sweep == Sweep::Half {
            k = k.clamp(0, 1);
        }
        k
    }

    /// The parameter at angle `phi` and its first `D` derivatives in the angle, in any
    /// scalar with sine and cosine (in [`Ivl`](scx_num::interval::Ivl) an enclosure over
    /// every arc `phi` meets), on the arc `side` picks at a break: [`Self::parameter`] in
    /// closed form for the 2-D kind whose coordinate is an angle's parameter (research 63
    /// §4.11).
    ///
    /// On arc `k`, with `psi` the angle from its middle, the parameter is
    /// `(k + 1/2) L + tau / a` with `tau = tan(psi / 2) = sin psi / (1 + cos psi)` (the
    /// denominator at least `1 + cos(pi/4)`). Then `tau' = (1 + tau^2) / 2` and, for
    /// `n >= 1`, `tau^(n+1) = (1/2) sum_j C(n, j) tau^(j) tau^(n-j)`: no allocation, `D^2`
    /// products. The map is `C^1` at a break and not `C^2` (`tau''` changes sign there).
    #[must_use]
    pub fn parameter_jet<T: Trig, const D: usize>(self, phi: T, side: Approach) -> (T, [T; D]) {
        /// Past this many arcs an interval's enclosure is the whole line.
        const MAX_ARCS: i64 = 8;
        // The single arc's one formula, whatever the angle.
        if self.is_mobius() {
            return self.arc_jet(phi, 0.0);
        }
        let (lo, hi) = phi.ends();
        let (first, last) = if lo == hi {
            let k = self.arc_of_angle(lo, side);
            (k, k)
        } else {
            let first = self.arc_of_angle(lo, Approach::Above);
            (first, self.arc_of_angle(hi, Approach::Below).max(first))
        };
        if last.saturating_sub(first) > MAX_ARCS {
            return (T::undefined(), [T::undefined(); D]);
        }
        let mut out: Option<(T, [T; D])> = None;
        for k in first..=last {
            let one = self.on_arc::<T, D>(phi, k, first == last);
            out = Some(match out {
                None => one,
                Some((v, d)) => {
                    let mut joined = d;
                    for (j, x) in joined.iter_mut().zip(one.1) {
                        *j = j.join(x);
                    }
                    (v.join(one.0), joined)
                }
            });
        }
        out.unwrap_or_else(|| (T::undefined(), [T::undefined(); D]))
    }

    /// [`Self::parameter_jet`] with arc `k`'s formula, `phi` clipped to the arc unless it is
    /// the only one.
    fn on_arc<T: Trig, const D: usize>(self, phi: T, k: i64, only: bool) -> (T, [T; D]) {
        let l = T::lift;
        let phi = if only {
            phi
        } else {
            let low = self.start() + k as f64 * FRAC_PI_2;
            // The half turn's end arcs continue past its ends.
            let half_end = |end: i64| self.sweep == Sweep::Half && k == end;
            let lo = if half_end(0) { f64::NEG_INFINITY } else { low };
            let hi = if half_end(1) {
                f64::INFINITY
            } else {
                low + FRAC_PI_2
            };
            phi.clip(lo, hi)
        };
        let psi = (phi - l(self.start())) - l(k as f64 * FRAC_PI_2 + FRAC_PI_4);
        self.arc_jet(psi, (k as f64 + 0.5) * self.span)
    }

    /// The parameter `middle + tau / rate` and its derivatives in the angle, `tau` the
    /// tangent of half `psi`, the angle from the arc's middle (an arc's formula, whole).
    fn arc_jet<T: Trig, const D: usize>(self, psi: T, middle: f64) -> (T, [T; D]) {
        let l = T::lift;
        let (s, c) = psi.sin_cos();
        let one = l(1.0);
        let tau = s / (one + c);
        let rate = l(self.rate());
        let value = l(middle) + tau / rate;
        // tau^(n) for n = 1..=D, in d[n - 1].
        let mut d = [l(0.0); D];
        for n in 0..D {
            let next = if n == 0 {
                (one + tau * tau) * l(0.5)
            } else {
                let nth = |j: usize| match j.checked_sub(1) {
                    None => tau,
                    Some(i) => d.get(i).copied().unwrap_or_else(|| l(0.0)),
                };
                let mut sum = l(0.0);
                let mut binom = 1.0;
                for j in 0..=n {
                    sum = sum + l(binom) * nth(j) * nth(n - j);
                    binom = binom * (n - j) as f64 / (j + 1) as f64;
                }
                sum * l(0.5)
            };
            if let Some(slot) = d.get_mut(n) {
                *slot = next;
            }
        }
        (value, d.map(|x| x / rate))
    }

    /// [`Self::of_direction`]'s formula on arc `q` (`0..4` on the turn, `0..2` on the half
    /// turn) as a truncated Taylor series in any ring: `x`, `y` and `r` hold the leading
    /// coefficients of a direction's components and of its length `|(x, y)|`, and `out`
    /// receives as many of the parameter's (the shortest slice decides how many).
    ///
    /// `(x, y)` is turned back by the arc's middle angle to `(x', y')`; then
    /// `tau = y' / (r + x')` and the parameter is `(q + 1/2) L + tau / a`. The division is
    /// the series quotient `tau_n = (y'_n - sum_{j=1..n} (r + x')_j tau_{n-j}) / (r + x')_0`,
    /// so no allocation and `n^2 / 2` products. On the arc the denominator is at least
    /// `(1 + cos(pi/4)) r`; past it the formula continues smoothly to the opposite direction.
    pub(crate) fn direction_series<T: Ring>(
        self,
        q: usize,
        x: &[T],
        y: &[T],
        r: &[T],
        out: &mut [T],
    ) {
        let (cm, sm) = self.mid(q);
        let (cm, sm) = (T::lift(cm), T::lift(sm));
        let n = out.len().min(x.len()).min(y.len()).min(r.len());
        let at = |s: &[T], i: usize| s.get(i).copied().unwrap_or_else(|| T::lift(0.0));
        let den = |i: usize| at(r, i) + (cm * at(x, i) + sm * at(y, i));
        let num = |i: usize| cm * at(y, i) - sm * at(x, i);
        let d0 = den(0);
        for i in 0..n {
            let mut acc = num(i);
            for j in 1..=i {
                acc = acc - den(j) * at(out, i - j);
            }
            if let Some(slot) = out.get_mut(i) {
                *slot = acc / d0;
            }
        }
        let rate = T::lift(self.rate());
        for (i, slot) in out.iter_mut().take(n).enumerate() {
            *slot = if i == 0 {
                T::lift(self.mid_param(q as i64)) + *slot / rate
            } else {
                *slot / rate
            };
        }
    }

    /// Bounds of `|d/dt (cos phi, sin phi)|` and `|d^2/dt^2 (cos phi, sin phi)|` at every
    /// `t`, on any arc's formula and past its ends: the `n`-th derivative is
    /// `2 n! (i a)^n q^(n + 1)` (module docs) with `|q| = 1 / sqrt(1 + tau^2) <= 1`, so `2 a`
    /// and `4 a^2`, rounded up. The arcs meet with one tangent at a break, so these bound a
    /// chord's distance from the circle across breaks too (PF1723: an analytic surface's
    /// second partials, where its NURBS form's hull is far looser).
    #[must_use]
    pub fn rates_most(self) -> [f64; 2] {
        let a = self.rate() * (1.0 + 4.0 * f64::EPSILON);
        let pad = 1.0 + 8.0 * f64::EPSILON;
        [2.0 * a * pad, 4.0 * a * a * pad]
    }

    /// Whether this is a periodic turn (else the half turn).
    pub fn is_turn(self) -> bool {
        self.sweep == Sweep::Turn
    }

    /// The length of the parameter this direction is defined over: a turn's period, or
    /// the half turn's `[0, 1]`.
    pub fn length(self) -> f64 {
        if self.is_mobius() {
            return f64::INFINITY;
        }
        self.count() as f64 * self.span
    }

    /// Whether the parameters `lo ..= hi` fit this direction's [`Arcs::bezier`]: within one
    /// turn, past it only by the rounding of its ends (a window converted from degrees,
    /// `-180 .. 180` landing an ulp long, is the whole turn), or inside the half turn's
    /// `[0, 1]`.
    pub fn fits(self, lo: f64, hi: f64) -> bool {
        self.fits_near(lo, hi, 0.0)
    }

    /// [`Arcs::fits`] for a parameter that is a length along points whose coordinates are as
    /// large as `scale` (the same unit): the ends may also carry the rounding of those
    /// coordinates ([`Arcs::point_slack`], at most [`NEAR_ARC_PART`] of one arc).
    pub fn fits_near(self, lo: f64, hi: f64, scale: f64) -> bool {
        if self.is_turn() {
            hi - lo <= self.length() + self.slack(lo, hi).max(self.near_slack(scale))
        } else {
            0.0 <= lo && hi <= self.length()
        }
    }

    /// The rounding of points whose coordinates are as large as `scale`, [`TURN_ULPS`]
    /// ulps of it: far above the ulps of a range's own size when the surface sits far from
    /// the origin (a face's uv box on a cylinder at `1e5` runs `1e-11` past its turn, where
    /// the turn is `6e-3`; PF3011). Zero for a `scale` that is not finite and positive.
    #[must_use]
    pub fn point_slack(scale: f64) -> f64 {
        let slack = TURN_ULPS * f64::EPSILON * scale;
        if slack.is_finite() && slack > 0.0 {
            slack
        } else {
            0.0
        }
    }

    /// The rounding of points as large as `scale` that a range's ends may carry past a turn
    /// or a break: [`Arcs::point_slack`], at most [`NEAR_ARC_PART`] of one arc.
    fn near_slack(self, scale: f64) -> f64 {
        Self::point_slack(scale).min(NEAR_ARC_PART * self.span)
    }

    /// `(cos, sin)` at the break where span `k` starts, exactly: a quarter turn from the
    /// start angle times `k`.
    fn at_break(self, k: i64) -> (f64, f64) {
        let quarter = match self.sweep {
            Sweep::Turn => k,
            Sweep::Half => k - 1,
            // No break (`start_of` is infinite, so `bezier` never asks).
            Sweep::Mobius => 0,
        };
        match quarter.rem_euclid(4) {
            0 => (1.0, 0.0),
            1 => (0.0, 1.0),
            2 => (-1.0, 0.0),
            _ => (0.0, -1.0),
        }
    }

    /// The rounding a range's ends may carry past a turn or a break ([`TURN_ULPS`]).
    fn slack(self, lo: f64, hi: f64) -> f64 {
        TURN_ULPS * f64::EPSILON * lo.abs().max(hi.abs()).max(self.length())
    }

    /// The arcs over `[lo, hi]` as a clamped rational quadratic (`to_nurbs`, 63 §4.8):
    /// the knots, `lo` and `hi` three times and every break strictly between them twice,
    /// and per control point the unit circle's point `(c, s)` and its weight.
    ///
    /// Each knot span is one arc, or the part of it inside `[lo, hi]`, with the arc's own
    /// formula, so the image at `t` is `cos_sin(t)` of the arc that holds `t`: the same
    /// parameter, no reparameterisation. In `tau` (the module docs) the arc's homogeneous
    /// form `(1 - tau^2, 2 tau, 1 + tau^2)` is a quadratic polynomial, and `tau` is affine in
    /// `t`, so the part over `[tau_a, tau_b]` has the control points of its blossom
    /// `(1 - x y, x + y, 1 + x y)` at `(tau_a, tau_a)`, `(tau_a, tau_b)` and `(tau_b, tau_b)`,
    /// turned to the arc's middle. The weights `1 + x y` are positive (`|tau| <= tan(pi/8)`),
    /// and at a break the point is the axis exactly.
    ///
    /// An end past a break by no more than the rounding `to_nurbs` allows past a turn (a
    /// face's uv box rounded out a few ulps) does not open a span of its own: the arc
    /// before it runs on to that end by its own formula, whose `tau` is affine in `t`, so
    /// the image is no less exact. A sliver span of a few ulps left the patch at the seam
    /// too thin for a certified test to place a point on.
    ///
    /// `lo < hi`, both finite and inside one copy of the direction's domain (checked by the
    /// caller): at most five spans.
    pub fn bezier(self, lo: f64, hi: f64) -> (Vec<f64>, Vec<(f64, f64, f64)>) {
        self.bezier_near(lo, hi, 0.0)
    }

    /// [`Arcs::bezier`] for ends that may carry also the rounding of points whose
    /// coordinates are as large as `scale` ([`Arcs::fits_near`]).
    pub fn bezier_near(self, lo: f64, hi: f64, scale: f64) -> (Vec<f64>, Vec<(f64, f64, f64)>) {
        let (knots, ctrl, _) = self.bezier_run_on(lo, hi, self.near_slack(scale), 0.0);
        (knots, ctrl)
    }

    /// [`Arcs::bezier_near`], and an end that passes a break by more than those roundings opens no
    /// span of its own either where the arc before, run on to it, stays within the angle `apart`
    /// of `cos_sin` ([`Arcs::bezier_past`], each end by itself). A face's uv box encloses its
    /// pcurves, so it can end past the arc by more than the parameter's and the points' own ulps:
    /// a round r 3 ending on a corner's rib had a box `3.1e-13` past its quarter, against a slack
    /// of `2.7e-13`, and its net a span that long whose normal was a rounding (the check's
    /// `SurfaceFlaw` `Crease`; PF8396).
    pub fn bezier_same(
        self,
        lo: f64,
        hi: f64,
        scale: f64,
        apart: f64,
    ) -> (Vec<f64>, Vec<(f64, f64, f64)>) {
        let whole = hi - lo >= self.length() - self.slack(lo, hi);
        let apart = if whole { 0.0 } else { apart };
        let (knots, ctrl, _) = self.bezier_run_on(lo, hi, self.near_slack(scale), apart);
        (knots, ctrl)
    }

    /// [`Arcs::bezier`] for ends that may pass a break by a tolerance: an end whose arc before
    /// the break, run on to it, stays within the angle `apart` (radians) of `cos_sin` at every
    /// `t` ([`Arcs::run_on_angle`] of the length it passes the break by) opens no span of its
    /// own. The run-on arc ends on `cos_sin`'s own point at the end, so with its tangent and its
    /// normal: what continues past the end leaves from where the circle is, however far it goes.
    /// Between, it stays on the circle, the angle at a `t` off by at most the third value (both
    /// ends' together).
    ///
    /// A range a whole turn long opens every span: its two ends are one point, which run on by
    /// two arcs would have two weights, and the image would not close.
    pub fn bezier_past(
        self,
        lo: f64,
        hi: f64,
        apart: f64,
    ) -> (Vec<f64>, Vec<(f64, f64, f64)>, f64) {
        let whole = hi - lo >= self.length() - self.slack(lo, hi);
        self.bezier_run_on(lo, hi, 0.0, if whole { 0.0 } else { apart })
    }

    /// The most an arc run on by `d` past its break, to `cos_sin`'s own point there, is off
    /// `cos_sin` at the same parameter, in radians; infinite past [`NEAR_ARC_PART`] of the arc.
    ///
    /// With `T = tan(pi / 8)` and `s = 2 T d / span`, the next arc's point at `d` is at
    /// `x = (1 - T + s) / (1 + T - s)` in this arc's `tau`, which is `T + s + c`,
    /// `c = s^2 / (1 + T - s)` (`T^2 + 2 T = 1`), where the arc's own formula is at `T + s`.
    /// Taking `tau` affinely to `x` instead moves it by at most `c` anywhere, and the angle
    /// `2 atan(tau)` by at most `2 c / (1 + T^2)`: `0.83 (d / span)^2`. Past the break the arc's
    /// own formula is behind `cos_sin` by as much, and the shift ahead, so they do not add.
    ///
    /// The larger slope of `2 atan` near the arc's middle does not add to it: `tau` moves there by
    /// the part `(tau + T) / (2 T) <= (1 + tau^2) / (1 + T^2)` of `c` for the high end, and by
    /// the mirrored part for the low end. With both ends run on, each is taken against the other's
    /// end where it now is, and the arc's extra length in `tau` (at most `2 T` times
    /// [`NEAR_ARC_PART`], and its `c`) stays well within the same inequality.
    #[must_use]
    pub fn run_on_angle(self, d: f64) -> f64 {
        if d <= 0.0 {
            0.0
        } else if d <= NEAR_ARC_PART * self.span {
            2.0 * self.run_on_tau(d) / (1.0 + TAN_PI_8 * TAN_PI_8)
        } else {
            f64::INFINITY
        }
    }

    /// `c` of [`Arcs::run_on_angle`]: how far past its own `tau` an arc run on by `d` ends.
    fn run_on_tau(self, d: f64) -> f64 {
        let s = 2.0 * TAN_PI_8 * d / self.span;
        s * s / (1.0 + TAN_PI_8 - s)
    }

    /// Whether [`Arcs::bezier`] over `[lo, hi]` runs an arc on past its break to an end and stays
    /// `cos_sin` at every `t`: the angles both ends' arcs are off by together
    /// ([`Arcs::run_on_angle`]) are at most `apart`. The length an end may pass a break by grows
    /// with the parameter (64 ulps of it), so many turns from zero it is no rounding of the arc.
    /// Not of a range a whole turn long, whose two ends are one point and close only on spans of
    /// their own.
    #[must_use]
    pub fn runs_on(self, lo: f64, hi: f64, apart: f64) -> bool {
        let slack = self.slack(lo, hi);
        if !(lo < hi && hi - lo < self.length() - slack) {
            return false;
        }
        let ends = self.ends_past(lo, hi, |d| d <= slack);
        ends.past != [0.0; 2]
            && ends
                .past
                .into_iter()
                .map(|d| self.run_on_angle(d))
                .sum::<f64>()
                <= apart
    }

    /// The parameter span `k` starts at. The single arc has no break: its one span reaches past
    /// any end.
    fn edge(self, k: i64) -> f64 {
        match self.sweep {
            Sweep::Mobius if k <= 0 => f64::NEG_INFINITY,
            Sweep::Mobius => f64::INFINITY,
            Sweep::Turn | Sweep::Half => self.start_of(k),
        }
    }

    /// The arcs a net over `[lo, hi]` opens spans for, where an end past a break by a length
    /// `runs` takes stays on the arc before it.
    fn ends_past(self, lo: f64, hi: f64, runs: impl Fn(f64) -> bool) -> Ends {
        let mut first = self.piece(lo, Approach::Above).k;
        let mut last = self.piece(hi, Approach::Below).k.max(first);
        let (mut below, mut above) = (0.0, 0.0);
        if last > first && runs(hi - self.edge(last)) {
            above = (hi - self.edge(last)).max(0.0);
            last -= 1;
        }
        if last > first && runs(self.edge(first + 1) - lo) {
            below = (self.edge(first + 1) - lo).max(0.0);
            first += 1;
        }
        Ends {
            first,
            last,
            past: [below, above],
        }
    }

    /// The arcs over `[lo, hi]`, an end past a break by at most the length `past`, or by one
    /// whose [`Arcs::run_on_angle`] is at most `apart`, on the arc before; and those angles' sum.
    fn bezier_run_on(
        self,
        lo: f64,
        hi: f64,
        past: f64,
        apart: f64,
    ) -> (Vec<f64>, Vec<(f64, f64, f64)>, f64) {
        let slack = self.slack(lo, hi).max(past);
        let runs = |d: f64| d <= slack || self.run_on_angle(d) <= apart;
        let Ends {
            first,
            last,
            past: [below, above],
        } = self.ends_past(lo, hi, runs);
        let spans = usize::try_from(last - first + 1).unwrap_or(1);
        let mut knots = Vec::with_capacity(2 * spans + 4);
        let mut ctrl = Vec::with_capacity(2 * spans + 1);
        knots.extend([lo; 3]);
        let one = |x: f64, y: f64, rot: (f64, f64)| {
            let w = 1.0 + x * y;
            let (a, b) = ((1.0 - x * y) / w, (x + y) / w);
            (rot.0 * a - rot.1 * b, rot.1 * a + rot.0 * b, w)
        };
        let w_break = 1.0 + TAN_PI_8 * TAN_PI_8;
        for k in first..=last {
            let piece = Piece {
                k,
                q: match self.sweep {
                    Sweep::Turn => usize::try_from(k.rem_euclid(4)).unwrap_or(0),
                    Sweep::Half => usize::try_from(k.clamp(0, 1)).unwrap_or(0),
                    Sweep::Mobius => 0,
                },
            };
            let (a, b) = (self.edge(k), self.edge(k + 1));
            let ta = if k == first { lo } else { a };
            let tb = if k == last { hi } else { b };
            let xa = if ta == a {
                -TAN_PI_8
            } else if k == first && below > 0.0 {
                self.tau(ta, piece) - self.run_on_tau(below)
            } else {
                self.tau(ta, piece)
            };
            let xb = if tb == b {
                TAN_PI_8
            } else if k == last && above > 0.0 {
                self.tau(tb, piece) + self.run_on_tau(above)
            } else {
                self.tau(tb, piece)
            };
            let rot = self.mid(piece.q);
            if k == first {
                ctrl.push(if ta == a {
                    let (c, s) = self.at_break(k);
                    (c, s, w_break)
                } else {
                    one(xa, xa, rot)
                });
            }
            ctrl.push(one(xa, xb, rot));
            ctrl.push(if tb == b {
                let (c, s) = self.at_break(k + 1);
                (c, s, w_break)
            } else {
                one(xb, xb, rot)
            });
            if k != last {
                knots.extend([b; 2]);
            }
        }
        knots.extend([hi; 3]);
        let apart = [below, above].map(|d| self.run_on_angle(d));
        (knots, ctrl, apart[0] + apart[1])
    }

    /// The length of one arc in the parameter.
    #[must_use]
    pub const fn span(self) -> f64 {
        self.span
    }

    /// The breaks strictly inside `(lo, hi)`, in order: the parameters where [`Arcs::piece`]
    /// moves to the next arc, each the value `piece` compares against, bit for bit. A turn
    /// breaks every quarter; the half turn once, at its middle (past its ends the end arcs
    /// continue). `None` when `lo` or `hi` is not finite or out of order, or more than
    /// 4,096 breaks lie between them (an interval over a thousand turns, which no caller
    /// splits).
    pub fn breaks(self, lo: f64, hi: f64) -> Option<Vec<f64>> {
        if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
            return None;
        }
        let ks = match self.sweep {
            Sweep::Mobius => return Some(Vec::new()),
            Sweep::Half => 1..=1,
            Sweep::Turn => {
                let k0 = (lo / self.span).floor();
                let k1 = (hi / self.span).ceil();
                if (k1 - k0).is_nan() || k1 - k0 > 4_096.0 {
                    return None;
                }
                // Finite and within 4,096 of each other, so both fit an `i64`.
                (k0 as i64)..=(k1 as i64)
            }
        };
        Some(
            ks.map(|k| self.start_of(k))
                .filter(|&b| lo < b && b < hi)
                .collect(),
        )
    }
}

/// One arc of a direction whose formula is read past the arc's ends, as a proof over a box
/// homed on it does ([`Arcs::home`]).
///
/// The formulas of two arcs that meet at a break are the same circle's, so the one continued
/// past the break gives the other's points at another parameter: at `x` arcs past the break,
/// the point the next arc has at `x / (1 + k x)`, with `k = 2 - sqrt(2)`
/// (`tau' = (tau - 1) / (tau + 1)`, `psi` turned by a quarter). The two parameters agree to
/// first order at the break: the parameter is `C1` across it and no more.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HomeArc {
    k: i64,
    span: f64,
    /// The breaks the arc ends at; infinite where its formula is the only one past the end.
    ends: [f64; 2],
}

/// `2 - sqrt(2)`, enclosed, and wide enough for the rounding of the formulas' constants.
const BEND: Ivl = Ivl::new(0.585_786_437_626_904, 0.585_786_437_626_906);

/// The formulas' values at a break, from either arc, agree within this share of an arc.
const AT_BREAK: f64 = 8.0 * f64::EPSILON;

impl HomeArc {
    /// The direction's parameters of the points this arc's formula has over `x`, with their
    /// rate by this arc's parameter; `None` where `x` reaches past the next arc.
    #[must_use]
    pub fn own(self, x: Ivl) -> Option<(Ivl, Ivl)> {
        let one = Ivl::from(1.0);
        let [a, b] = self.past(x);
        let s = a.max(b);
        if s == 0.0 {
            return Some((x, one));
        }
        if s > 2.0 || s.is_nan() {
            return None;
        }
        let l = Ivl::from(self.span);
        let pad = Ivl::new(-AT_BREAK, AT_BREAK);
        let turned = |w: Ivl| (w / (one + BEND * w) + pad) * l;
        let [lo, hi] = self.ends;
        // an end of `x` on the arc stays; one past it moves back towards it
        let own = |e: f64| {
            let e = Ivl::from(e);
            if e.lo > hi {
                Ivl::from(hi) + turned((e - Ivl::from(hi)) / l)
            } else if e.lo < lo {
                Ivl::from(lo) - turned((Ivl::from(lo) - e) / l)
            } else {
                e
            }
        };
        let rate = one / (one + BEND * Ivl::from(s)).sqr();
        Some((Ivl::new(own(x.lo).lo, own(x.hi).hi), Ivl::new(rate.lo, 1.0)))
    }

    /// The breaks the arc ends at, infinite where its formula continues past the end.
    #[must_use]
    pub const fn ends(self) -> [f64; 2] {
        self.ends
    }

    /// How far past the arc's ends `x` reaches, in arcs: below its start and above its end.
    fn past(self, x: Ivl) -> [f64; 2] {
        let [lo, hi] = self.ends;
        let l = Ivl::from(self.span);
        let over = |d: Ivl| if d.hi > 0.0 { (d / l).hi } else { 0.0 };
        [
            over(Ivl::from(lo) - Ivl::from(x.lo)),
            over(Ivl::from(x.hi) - Ivl::from(hi)),
        ]
    }

    /// A bound on how far the parameter of a point moves from this arc's formula to the
    /// direction's own, for the points this arc's formula has over `x`: zero on the arc, and
    /// at most `k s^2` arcs where `x` reaches `s` arcs past it. Infinite where `x` reaches
    /// past the next arc.
    #[must_use]
    pub fn moved(self, x: Ivl) -> f64 {
        let [a, b] = self.past(x);
        let s = a.max(b);
        if s == 0.0 {
            return 0.0;
        }
        // the next arc ends at `s / (1 + k s) = 1`, past `s = 2`
        if s > 2.0 || s.is_nan() {
            return f64::INFINITY;
        }
        ((BEND * Ivl::from(s).sqr() + Ivl::from(AT_BREAK)) * Ivl::from(self.span)).hi
    }

    /// This arc's parameters of the points the direction has over `x`, with a bound on the
    /// rate of the one by the other there; `None` where `x` reaches past half the next arc.
    #[must_use]
    pub fn read(self, x: Ivl) -> Option<(Ivl, f64)> {
        let [a, b] = self.past(x);
        if !(a <= 0.5 && b <= 0.5) {
            return None;
        }
        let one = Ivl::from(1.0);
        let l = Ivl::from(self.span);
        let further = |s: f64| {
            let s = Ivl::from(s);
            ((s / (one - BEND * s) + Ivl::from(AT_BREAK)) * l).hi
        };
        let rate = |s: f64| (one / (one - BEND * Ivl::from(s)).sqr()).hi;
        let [lo, hi] = self.ends;
        let out = Ivl::new(
            if a > 0.0 {
                (Ivl::from(lo) - Ivl::from(further(a))).lo
            } else {
                x.lo
            },
            if b > 0.0 {
                (Ivl::from(hi) + Ivl::from(further(b))).hi
            } else {
                x.hi
            },
        );
        Some((
            out,
            if a > 0.0 || b > 0.0 {
                rate(a.max(b))
            } else {
                1.0
            },
        ))
    }

    /// `x` and the rate `dx`, enclosed with `other`'s formula, with this arc's; `None` unless
    /// the arcs are one or meet at a break.
    #[must_use]
    pub fn carry(self, other: Self, x: Ivl, dx: Ivl) -> Option<(Ivl, Ivl)> {
        let one = Ivl::from(1.0);
        let l = Ivl::from(self.span);
        let pad = Ivl::new(-AT_BREAK, AT_BREAK) * l;
        // `other`'s parameter as arcs past the break, and this arc's back from them
        let turned = |w: Ivl| {
            let d = one - BEND * w;
            (d.lo > 0.0).then(|| (w / d, one / d.sqr()))
        };
        let [lo, hi] = self.ends;
        if other.k == self.k {
            Some((x, dx))
        } else if other.k.checked_sub(1) == Some(self.k) {
            let (y, r) = turned((x - Ivl::from(hi)) / l)?;
            Some((Ivl::from(hi) + l * y + pad, dx * r))
        } else if other.k.checked_add(1) == Some(self.k) {
            let (y, r) = turned((Ivl::from(lo) - x) / l)?;
            Some((Ivl::from(lo) - l * y + pad, dx * r))
        } else {
            None
        }
    }
}

impl Arcs {
    /// The arc whose formula a box about `near` is read with ([`Arcs::piece`] from above).
    #[must_use]
    pub fn home(self, near: f64) -> HomeArc {
        let k = self.piece(near, Approach::Above).k;
        let (first, last) = match self.sweep {
            Sweep::Turn => (false, false),
            Sweep::Half => (k <= 0, k >= 1),
            Sweep::Mobius => (true, true),
        };
        HomeArc {
            k,
            span: self.span,
            ends: [
                if first {
                    f64::NEG_INFINITY
                } else {
                    self.start_of(k)
                },
                if last {
                    f64::INFINITY
                } else {
                    self.start_of(k.saturating_add(1))
                },
            ],
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_single_arc_comparison_uses_a_lower_bound_for_tan_pi_over_eight() {
        // tan(pi/8) = sqrt(2) - 1.
        let root = Expansion::of(1.0).add(&Expansion::of(TAN_PI_8));
        assert!(root.mul(&root).sub(&Expansion::of(2.0)).sign() < 0);
    }

    /// Past an end where no arc follows the formula is the direction's own, however far: nothing
    /// is owed there, and an interval that stays short of an arc's other end owes nothing either.
    #[test]
    fn a_formula_with_no_arc_past_its_end_moves_no_parameter() {
        let half = Arcs::half();
        let (first, last) = (half.home(0.25), half.home(0.75));
        assert_eq!(first.ends()[0], f64::NEG_INFINITY);
        assert_eq!(last.ends()[1], f64::INFINITY);
        for (arc, x) in [
            (first, Ivl::new(-10.0, first.ends()[1] - 0.1)),
            (last, Ivl::new(last.ends()[0] + 0.1, 10.0)),
        ] {
            assert_eq!(arc.moved(x), 0.0, "{arc:?}");
            assert_eq!(arc.own(x), Some((x, Ivl::from(1.0))), "{arc:?}");
            assert_eq!(arc.read(x), Some((x, 1.0)), "{arc:?}");
        }
    }

    /// PF8349: over a range each Taylor coefficient holds the derivative over `n!` at points
    /// of it, on every quarter arc, and is no wider than the derivative's own change over the
    /// range allows (a few times the range's length).
    #[test]
    fn the_taylor_coefficients_hold_the_derivatives() {
        let turn = Arcs::turn(1.0);
        for k in -3..5 {
            for (from, len) in [(0.0, 0.25), (0.07, 0.01), (0.1, 0.0)] {
                let lo = 0.25 * f64::from(k) + from;
                let hi = lo + len;
                let piece = turn.piece(0.5 * (lo + hi), Approach::Above);
                let c = turn.cos_sin_taylor::<5>(Ivl::new(lo, hi), piece);
                for i in 0..=8 {
                    let t = lo + len * f64::from(i) / 8.0;
                    let side = if i == 8 && len > 0.0 {
                        Approach::Below
                    } else {
                        Approach::Above
                    };
                    let at = turn.trig::<4>(t, side);
                    let mut fact = 1.0;
                    for (n, &(x, y)) in c.iter().enumerate() {
                        if n > 0 {
                            fact *= n as f64;
                        }
                        let (dx, dy) = at.nth(n);
                        for (range, d) in [(x, dx / fact), (y, dy / fact)] {
                            let slack = 1e-12 * d.abs().max(1.0);
                            assert!(
                                range.lo - slack <= d && d <= range.hi + slack,
                                "{t} order {n}: {d} not in {range:?}"
                            );
                            // the rate is under 4, so a derivative over n! under 2 * 4^n and
                            // its slope under 8 (n + 1) 4^n
                            let most = 32.0 * (n as f64 + 1.0) * f64::from(1_u32 << (2 * n)) * len;
                            assert!(range.hi - range.lo <= most + 1e-9, "{t} order {n}");
                        }
                    }
                }
            }
        }
    }

    /// PF1723: the rates bound the cosine and sine's first two derivatives on every arc and
    /// across its breaks, and are reached at the arcs' middles.
    /// An end runs on only where the angles both ends are off by together stay a rounding, and a
    /// whole turn never does.
    #[test]
    fn ends_run_on_by_the_angle_they_are_off_by_together() {
        let (t, apart) = (Arcs::turn(1.0), 4.0 * f64::EPSILON);
        assert!(t.runs_on(0.0, 0.25 + 6.7e-16, apart));
        assert!(t.runs_on(-3.5e-16, 0.25, apart));
        assert!(!t.runs_on(0.0, 0.25, apart) && !t.runs_on(0.0, 0.2, apart));
        assert!(!t.runs_on(-3.5e-16, 1.0 + 6.7e-16, apart));
        // thirty ulps past at either end is a rounding, at both ends it is not
        let a = 1_048_576.0_f64;
        let d = 30.0 * (a.next_up() - a);
        for a in [a, -a] {
            assert!(t.runs_on(a, a + 0.25 + d, apart) && t.runs_on(a - d, a + 0.25, apart));
            assert!(!t.runs_on(a - d, a + 0.25 + d, apart));
        }
        let a = 134_217_728.0_f64;
        assert!(!t.runs_on(a, (a + 0.25).next_up(), apart));
    }

    #[test]
    fn the_rates_bound_the_arcs_derivatives_and_are_reached() {
        for a in [Arcs::turn(1.0), Arcs::turn(12.566), Arcs::half()] {
            let [r1, r2] = a.rates_most();
            let (mut m1, mut m2) = (0.0_f64, 0.0_f64);
            for i in 0..=400 {
                let t = a.length() * f64::from(i) / 400.0;
                let j = a.trig::<2>(t, Approach::Above);
                let n = |(c, s): (f64, f64)| fmath::hypot(c, s);
                m1 = m1.max(n(j.nth(1)));
                m2 = m2.max(n(j.nth(2)));
            }
            assert!(m1 <= r1 && m2 <= r2, "{a:?}: {m1} {r1} {m2} {r2}");
            assert!(
                m1 >= 0.999 * r1 && m2 >= 0.999 * r2,
                "{a:?}: {m1} {r1} {m2} {r2}"
            );
        }
    }

    /// PF3011: a turn of `6e-3` on points at `2e5` is run past by `9e-12` at the start, the
    /// rounding of those points' coordinates: with their scale it fits, in four spans with no
    /// sliver, and without it the range is still refused; a larger overrun is refused too.
    #[test]
    fn a_turn_run_past_by_its_points_rounding_fits_near_them() {
        let a = Arcs::turn(2.0 * core::f64::consts::PI * 1e-3);
        let (lo, hi) = (-8.885766254740359e-12, a.length());
        assert!(!a.fits(lo, hi));
        assert!(a.fits_near(lo, hi, 2e5));
        assert!(!a.fits_near(lo, hi, 0.0));
        assert!(!a.fits_near(-1e-8, hi, 2e5));
        // However far the points, their rounding is at most a thousandth of a quarter.
        assert!(!a.fits_near(-1.6e-6, hi, 1e30));
        assert!(a.fits_near(-1.5e-6, hi, 1e30));
        assert_eq!(a.bezier_near(lo, hi, 2e5).1.len(), 9);
        assert_eq!(Arcs::point_slack(f64::NAN), 0.0);
        assert_eq!(Arcs::point_slack(-1.0), 0.0);
    }

    /// Row PF1062: a face's range on a turn that runs a few ulps past it at each end (a
    /// cylinder r 2.4's, 2.8e-14 past its period) is the turn: it fits, in four spans, with
    /// no sliver at either end.
    #[test]
    fn a_turn_run_past_by_its_ends_rounding_is_the_turn_in_four_spans() {
        let a = Arcs::turn(2.0 * core::f64::consts::PI * 2.4);
        let (lo, hi) = (-5.329070518200753e-15, 15.07964473723103);
        assert!(hi - lo > a.length());
        assert!(a.fits(lo, hi));
        let (knots, ctrl) = a.bezier(lo, hi);
        assert_eq!(ctrl.len(), 9, "{knots:?}");
        // Past it by more than rounding, it does not fit.
        assert!(!a.fits(lo, hi + 1e-9));
    }

    /// Row PF8396: the boxes of quarter rounds r 3 that end on a corner's ribs, past their arcs by a little
    /// more than the ulps of the parameter, are one span each, on the circle at the same
    /// parameter to a rounding; an end past by a real part of the arc keeps its span.
    #[test]
    fn a_quarter_run_past_by_its_box_s_rounding_is_one_span() {
        let a = Arcs::turn(2.0 * core::f64::consts::PI * 3.0);
        let apart = 2.0 * f64::EPSILON;
        for (lo, hi) in [
            (14.137166941153934, 18.849555921539075),
            (9.424777960768981, 14.137166941154256),
        ] {
            assert_eq!(a.bezier_near(lo, hi, 0.0).1.len(), 5);
            let (knots, ctrl) = a.bezier_same(lo, hi, 0.0, apart);
            assert_eq!((knots.len(), ctrl.len()), (6, 3));
            for i in 0..=64 {
                let x = f64::from(i) / 64.0;
                let b = [(1.0 - x) * (1.0 - x), 2.0 * x * (1.0 - x), x * x];
                let sum = |f: fn(&(f64, f64, f64)) -> f64| -> f64 {
                    ctrl.iter().zip(b).map(|(p, b)| f(p) * b).sum()
                };
                let w = sum(|p| p.2);
                let (c, s) = (sum(|p| p.0 * p.2) / w, sum(|p| p.1 * p.2) / w);
                let t = lo + (hi - lo) * x;
                let (c0, s0) = a.cos_sin(t, a.piece(t, Approach::Above));
                let off = fmath::hypot(c - c0, s - s0);
                assert!(off <= 16.0 * f64::EPSILON, "{t}: {off}");
            }
            assert_eq!(a.bezier_same(lo - 1e-6, hi, 0.0, apart).1.len(), 5);
        }
        // a whole turn closes on spans of its own
        assert_eq!(a.bezier_same(0.0, a.length(), 0.0, apart).1.len(), 9);
    }

    /// The point a home arc's formula has past its end is the direction's own at the
    /// parameter [`HomeArc`] says, both ways and at both ends.
    #[test]
    fn an_arc_read_past_its_end_is_the_next_at_another_parameter() {
        for (a, near) in [
            (Arcs::turn(1.0), 0.3),
            (Arcs::turn(7.3), -0.4),
            (Arcs::half(), 0.2),
            (Arcs::half(), 0.7),
        ] {
            let h = a.home(near);
            let l = a.span();
            let home = a.piece(near, Approach::Above);
            let [lo, hi] = h.ends();
            for (e, dir) in [(lo, -1.0), (hi, 1.0)] {
                if e.is_infinite() {
                    assert_eq!(h.moved(Ivl::from(near + dir * 3.0 * l)), 0.0);
                    continue;
                }
                for i in 0..=40 {
                    let x = e + dir * l * f64::from(i) / 100.0;
                    let (c, s) = a.cos_sin(x, home);
                    // the direction's parameter of that point, by bisection on the angle
                    let own = {
                        let (mut p, mut q) = (e, x);
                        let off = |t: f64| {
                            let (ct, st) = a.cos_sin(t, a.piece(t, Approach::Above));
                            dir * (ct * s - st * c)
                        };
                        for _ in 0..80 {
                            let m = 0.5 * (p + q);
                            if off(m) > 0.0 { p = m } else { q = m }
                        }
                        0.5 * (p + q)
                    };
                    let moved = h.moved(Ivl::from(x));
                    assert!((x - own).abs() <= moved + 1e-14, "{x} {own} {moved}");
                    assert!(moved <= 1.4 * (x - own).abs() + 1e-14, "{x} {own} {moved}");
                    let next = a.home(e + dir * 0.5 * l);
                    let (back, rate) = h.carry(next, Ivl::from(own), Ivl::from(1.0)).unwrap();
                    assert!(back.lo - 1e-14 <= x && x <= back.hi + 1e-14, "{x} {back:?}");
                    let (out, speed) = h.own(Ivl::from(x)).unwrap();
                    assert!(
                        out.lo - 1e-14 <= own && own <= out.hi + 1e-14,
                        "{own} {out:?}"
                    );
                    let inverse = 2.0 / (rate.lo + rate.hi);
                    assert!(
                        speed.lo <= inverse + 1e-12 && inverse <= speed.hi + 1e-12,
                        "{speed:?} {inverse}"
                    );
                    let (all, most) = h.read(Ivl::new(own.min(near), own.max(near))).unwrap();
                    assert!(all.lo - 1e-14 <= x && x <= all.hi + 1e-14, "{x} {all:?}");
                    assert!(rate.hi <= most * (1.0 + 1e-12), "{rate:?} {most}");
                    // the rate against a difference of the map
                    let d = 1e-6 * l;
                    let (q, _) = h.carry(next, Ivl::from(own + d), Ivl::from(1.0)).unwrap();
                    let fd = (q.mid() - back.mid()) / d;
                    assert!((fd - rate.mid()).abs() < 1e-5 * fd, "{fd} {rate:?}");
                }
            }
            assert_eq!(h.moved(Ivl::from(near)), 0.0);
            assert_eq!(h.read(Ivl::from(near)), Some((Ivl::from(near), 1.0)));
        }
        let a = Arcs::turn(1.0);
        assert_eq!(a.home(0.1).moved(Ivl::from(0.9)), f64::INFINITY);
        assert!(a.home(0.1).read(Ivl::from(0.45)).is_none());
        let zero = Ivl::from(0.0);
        assert!(a.home(0.1).carry(a.home(0.6), zero, zero).is_none());
    }

    #[test]
    fn piece_of_a_huge_parameter_does_not_overflow() {
        // `t / L` past `i64` saturates the index; stepping it must not overflow. A record
        // reader can hand any finite parameter here.
        for a in [Arcs::turn(1.0), Arcs::half()] {
            for t in [1.0e19, -1.0e19, f64::MAX, -f64::MAX] {
                for side in [Approach::Above, Approach::Below] {
                    let p = a.piece(t, side);
                    assert!(p.q < a.count(), "{t}: {p:?}");
                }
            }
        }
    }

    /// A range inside one arc gives the range of its cos and sin: they hold every sample and
    /// are tight to rounding (a quarter arc's cosine over `[0, 1/4]` is `[0, 1]`); a range
    /// across a break still holds them (the formula's own interval form).
    #[test]
    fn a_range_on_an_arc_has_the_tight_cos_and_sin() {
        use scx_num::interval::Ivl;
        let a = Arcs::turn(1.0);
        let piece = |t: f64| a.piece(t, Approach::Above);
        let (c, s) = a.cos_sin(Ivl::new(0.0, 0.25), piece(0.0));
        assert!(
            c.lo <= 1e-14 && c.lo >= -1e-14 && c.hi >= 1.0 && c.hi <= 1.0 + 1e-14,
            "{c:?}"
        );
        assert!(
            s.lo <= 1e-14 && s.lo >= -1e-14 && s.hi >= 1.0 && s.hi <= 1.0 + 1e-14,
            "{s:?}"
        );
        for (lo, hi) in [
            (0.3, 0.45),
            (0.5, 0.7),
            (0.76, 0.99),
            (0.0, 0.1),
            (0.6, 0.6),
        ] {
            let (c, s) = a.cos_sin(Ivl::new(lo, hi), piece(lo));
            let (phi0, phi1) = (a.angle(lo), a.angle(hi));
            let n = 40;
            for k in 0..=n {
                let t = lo + (hi - lo) * (f64::from(k) / f64::from(n));
                let phi = a.angle(t);
                let (ex, ey) = (fmath::cos(phi), fmath::sin(phi));
                assert!(c.lo <= ex && ex <= c.hi && s.lo <= ey && ey <= s.hi, "{t}");
            }
            // Tight: the width is that of the angles' cosine and sine at the two ends.
            let (x0, x1) = (fmath::cos(phi0), fmath::cos(phi1));
            let (y0, y1) = (fmath::sin(phi0), fmath::sin(phi1));
            assert!(
                c.hi - c.lo <= (x0 - x1).abs() + 1e-13,
                "{c:?} for {lo}..{hi}"
            );
            assert!(
                s.hi - s.lo <= (y0 - y1).abs() + 1e-13,
                "{s:?} for {lo}..{hi}"
            );
        }
        // Across a break: the formula's own form holds the samples.
        let (c, s) = a.cos_sin(Ivl::new(0.2, 0.3), piece(0.2));
        for k in 0..=20 {
            let t = 0.2 + 0.1 * (f64::from(k) / 20.0);
            let phi = a.angle(t);
            assert!(c.lo <= fmath::cos(phi) && fmath::cos(phi) <= c.hi);
            assert!(s.lo <= fmath::sin(phi) && fmath::sin(phi) <= s.hi);
        }
    }

    #[test]
    fn breaks_are_quarter_turns() {
        let a = Arcs::turn(1.0);
        for k in 0..=4 {
            let t = f64::from(k) * 0.25;
            let phi = a.angle(t);
            assert!((phi - f64::from(k) * FRAC_PI_2).abs() < 1e-15, "{k}: {phi}");
            let (c, s) = a.cos_sin(t, a.piece(t, Approach::Above));
            assert!((c - fmath::cos(phi)).abs() < 1e-15 && (s - fmath::sin(phi)).abs() < 1e-15);
        }
        let h = Arcs::half();
        assert!((h.angle(0.0) + FRAC_PI_2).abs() < 1e-15);
        assert!((h.angle(0.5)).abs() < 1e-15);
        assert!((h.angle(1.0) - FRAC_PI_2).abs() < 1e-15);
    }

    #[test]
    fn angle_and_parameter_invert() {
        for a in [Arcs::turn(1.0), Arcs::turn(7.3), Arcs::half()] {
            for i in 0..=200 {
                let t = a.span() * a.count() as f64 * (f64::from(i) / 200.0);
                let back = a.parameter(a.angle(t));
                assert!((back - t).abs() < 1e-14 * (1.0 + t.abs()), "{t} {back}");
            }
        }
    }

    #[test]
    fn of_direction_inverts_cos_sin() {
        for a in [Arcs::turn(1.0), Arcs::turn(7.3), Arcs::half()] {
            let end = a.span() * a.count() as f64;
            for i in 0..=400 {
                let t = end * (f64::from(i) / 400.0);
                let (c, s) = a.cos_sin(t, a.piece(t, Approach::Above));
                for scale in [1.0, 3.5e-7, 2.0e9] {
                    let back = a.of_direction(c * scale, s * scale);
                    let want = if a.sweep == Sweep::Turn && i == 400 {
                        0.0
                    } else {
                        t
                    };
                    assert!((back - want).abs() <= 1e-15 * end, "{t} {scale}: {back}");
                    assert!((0.0..end).contains(&back) || back == end && a.sweep == Sweep::Half);
                }
            }
            // Breaks along the axes are exact.
            for k in 0..a.count() {
                let t = a.span() * k as f64;
                let (c, s) = a.cos_sin(t, a.piece(t, Approach::Above));
                let (c, s) = (c.round(), s.round());
                assert_eq!(a.of_direction(c, s), t, "{k}");
            }
        }
        let h = Arcs::half();
        assert_eq!(h.of_direction(0.0, -2.0), 0.0);
        assert_eq!(h.of_direction(0.0, 2.0), 1.0);
        assert_eq!(Arcs::turn(1.0).of_direction(0.0, 0.0), 0.0);
        assert!(Arcs::turn(1.0).of_direction(f64::NAN, 1.0).is_nan());
    }

    /// The single arc of any extent: the angle from its middle and the parameter invert,
    /// the direction gives the parameter back, its cosine and sine are the standard-form
    /// rational quadratic's, and it has no break.
    #[test]
    fn a_single_arc_is_the_standard_form_conic() {
        let (lo, hi, extent) = (3.0_f64, 5.5_f64, 1.9_f64);
        let span = (hi - lo) * TAN_PI_8 / fmath::tan(0.25 * extent);
        let (mid, a) = (0.5 * (lo + hi), Arcs::mobius(span).unwrap());
        assert!(a.is_mobius() && !a.is_turn());
        let w = fmath::cos(0.5 * extent);
        for i in 0..=100 {
            let u = f64::from(i) / 100.0;
            let t = lo + (hi - lo) * u - mid;
            // The rational quadratic of weights (1, w, 1) over the unit arc, turned to its middle.
            let (b0, b1, b2) = ((1.0 - u) * (1.0 - u), 2.0 * u * (1.0 - u) * w, u * u);
            let den = b0 + b1 + b2;
            let h = 0.5 * extent;
            let x = (b0 * fmath::cos(h) + b1 * (1.0 / w) + b2 * fmath::cos(h)) / den;
            let y = (-b0 * fmath::sin(h) + b2 * fmath::sin(h)) / den;
            let (c, s) = a.cos_sin(t, a.piece(t, Approach::Above));
            assert!(
                (c - x / (x * x + y * y).sqrt()).abs() < 1e-14
                    && (s - y / (x * x + y * y).sqrt()).abs() < 1e-14
            );
            let psi = a.angle(t);
            assert!((psi - fmath::atan2(y, x)).abs() < 1e-14, "{u}");
            assert!((a.parameter(psi) - t).abs() < 1e-13);
            assert!((a.of_direction(x, y) - t).abs() < 1e-13);
            assert!((a.of_direction(3.0 * x, 3.0 * y) - t).abs() < 1e-13);
        }
        assert_eq!(a.breaks(-10.0, 10.0), Some(vec![]));
        assert_eq!(a.piece(4.0, Approach::Below), a.piece(4.0, Approach::Above));
        assert!(Arcs::mobius(f64::NAN).is_err() && Arcs::mobius(0.0).is_err());
        assert_eq!(a.mobius_span(), Some(span));
        assert_eq!(Arcs::half().mobius_span(), None);
    }

    #[test]
    fn sides_differ_only_at_breaks() {
        let a = Arcs::turn(1.0);
        assert_eq!(a.piece(0.25, Approach::Above).q, 1);
        assert_eq!(a.piece(0.25, Approach::Below).q, 0);
        assert_eq!(a.piece(0.0, Approach::Below).q, 3);
        assert_eq!(a.piece(0.3, Approach::Below).q, 1);
        let h = Arcs::half();
        assert_eq!(h.piece(0.0, Approach::Below).q, 0);
        assert_eq!(h.piece(1.0, Approach::Above).q, 1);
    }

    #[test]
    fn derivatives_match_differences() {
        let a = Arcs::turn(1.0);
        let t = 0.37;
        let j: ArcTrig<3> = a.trig(t, Approach::Above);
        let h = 1e-5;
        for n in 1..=3 {
            let lo: ArcTrig<3> = a.trig(t - h, Approach::Above);
            let hi: ArcTrig<3> = a.trig(t + h, Approach::Above);
            let fd = (
                (hi.nth(n - 1).0 - lo.nth(n - 1).0) / (2.0 * h),
                (hi.nth(n - 1).1 - lo.nth(n - 1).1) / (2.0 * h),
            );
            let scale = 1.0 + j.nth(n).0.abs();
            assert!((fd.0 - j.nth(n).0).abs() < 1e-5 * scale * [1.0, 10.0, 100.0, 1000.0][n]);
            assert!((fd.1 - j.nth(n).1).abs() < 1e-5 * scale * [1.0, 10.0, 100.0, 1000.0][n]);
        }
    }

    #[test]
    fn breaks_are_where_the_piece_changes() {
        for a in [
            Arcs::turn(1.0),
            Arcs::turn(core::f64::consts::TAU * 0.3),
            Arcs::half(),
        ] {
            let (lo, hi) = (-1.3, 2.7);
            let breaks = a.breaks(lo, hi).unwrap_or_default();
            assert!(!breaks.is_empty());
            for w in breaks.windows(2) {
                assert!(w[0] < w[1]);
            }
            // Between two breaks (and past the ends) the piece holds; at each it moves.
            let mut edges = vec![lo];
            edges.extend(&breaks);
            edges.push(hi);
            for w in edges.windows(2) {
                let p = a.piece(w[0], Approach::Above);
                let last = w[1].next_down();
                assert_eq!(
                    a.piece(last, Approach::Above),
                    p,
                    "{a:?} on [{}, {}]",
                    w[0],
                    w[1]
                );
            }
            for &b in &breaks {
                assert_ne!(
                    a.piece(b, Approach::Above),
                    a.piece(b.next_down(), Approach::Above)
                );
            }
        }
        assert!(Arcs::turn(1.0).breaks(0.0, 1e4).is_none());
        assert!(Arcs::turn(1.0).breaks(1.0, 0.0).is_none());
        assert_eq!(Arcs::turn(1.0).breaks(0.0, 0.25), Some(vec![]));
    }

    #[test]
    fn try_turn_checks_the_period_and_keeps_it() {
        for period in [1.0, 7.3, 2.0 * core::f64::consts::PI * 3.7, 1e-11, 1e300] {
            let a = Arcs::try_turn(period).unwrap();
            assert_eq!(a, Arcs::turn(period));
            assert_eq!(a.length().to_bits(), period.to_bits());
        }
        assert_eq!(
            Arcs::try_turn(0.0),
            Err(CurveError::Degenerate(Degenerate::Period { period: 0.0 }))
        );
        assert_eq!(
            Arcs::try_turn(-1.0).map_err(|e| e.name()),
            Err("degenerate_period")
        );
        assert_eq!(
            Arcs::try_turn(f64::NAN).map_err(|e| e.to_string()),
            Err("the period is not finite".to_owned())
        );
    }
    /// Row PF5101: ends a tolerance past a break open no span of their own where the arc run on
    /// to them stays within the angle allowed: it ends on the circle's own point to rounding, and
    /// is off it between by at most the angle it states (and by about that: it is no loose bound).
    /// Ends whose arc would be off by more, or past the cap, open one; and so does every end of a
    /// range a turn long.
    #[test]
    fn ends_a_tolerance_past_a_break_open_no_span() {
        let a = Arcs::turn(1.0);
        for (over, allowed, runs) in [
            (3.9e-11, 1e-12, true),
            (2.4e-4, 1e-6, true),
            (2.4e-4, 7e-7, false),
            (1e-6, 1e-12, false),
            (3.9e-11, 0.0, false),
            (1e-3, 1.0, false),
        ] {
            for (lo, hi) in [
                (0.25 - over, 0.5 + over),
                (0.25, 0.5 + over),
                (0.25 - over, 1.0),
            ] {
                let what = format!("{lo} {hi} {allowed}");
                let (knots, ctrl, apart) = a.bezier_past(lo, hi, allowed);
                let quarters = if hi > 0.9 { 3 } else { 1 };
                let ends = usize::from(lo < 0.25) + usize::from(hi > 0.5 && hi < 0.9);
                let spans = quarters + if runs { 0 } else { ends };
                assert_eq!(ctrl.len(), 2 * spans + 1, "{what}");
                assert_eq!((knots[0], knots[knots.len() - 1]), (lo, hi), "{what}");
                if !runs {
                    assert_eq!(apart, 0.0, "{what}");
                }
                let mut most = 0.0_f64;
                for (i, c) in ctrl.windows(3).step_by(2).enumerate() {
                    let (t0, t1) = (knots[2 * i + 2], knots[2 * i + 3]);
                    for j in 0..=64 {
                        let f = f64::from(j) / 64.0;
                        // every second read within the run-on part or as near the break
                        for f in [f, 1.0 - f * over, f * over] {
                            let b = [(1.0 - f) * (1.0 - f), 2.0 * f * (1.0 - f), f * f];
                            let sum = |g: fn(&(f64, f64, f64)) -> f64| {
                                b.iter().zip(c).map(|(b, p)| b * p.2 * g(p)).sum::<f64>()
                            };
                            let w = sum(|_| 1.0);
                            let t = t0 + (t1 - t0) * f;
                            let (x, y) = a.cos_sin(t, a.piece(t, Approach::Above));
                            let off = fmath::hypot(sum(|p| p.0) / w - x, sum(|p| p.1) / w - y);
                            assert!(off <= apart + 2e-15, "{what}: {off:e} at {t}");
                            most = most.max(off);
                            if t == lo || t == hi {
                                assert!(off < 2e-15, "{what}: {off:e} at the end {t}");
                            }
                        }
                    }
                }
                assert!(
                    apart < 1e-9 || most > 0.4 * apart,
                    "{what}: {most:e} of {apart:e}"
                );
            }
        }
        // a turn from just before a break: one weight at both ends
        let (_, ctrl, apart) = a.bezier_past(0.25 - 1e-6, 1.25 - 1e-6, 1.0);
        assert_eq!((ctrl.len(), apart), (11, 0.0));
        assert!((ctrl[0].2 - ctrl[10].2).abs() < 1e-15);
    }

    /// A turn whose ends are rounded a few ulps past its breaks (a face's uv box, 2e-14 past
    /// `4 pi` on a cylinder of radius 2) gives four spans, as the exact turn does, with no
    /// sliver span at either end; the end points are the circle's within rounding.
    #[test]
    fn a_turn_rounded_past_its_breaks_opens_no_sliver_span() {
        let a = Arcs::turn(4.0 * core::f64::consts::PI);
        let l = a.length();
        for (lo, hi) in [(0.0, l), (0.0, 12.566_370_614_359_192), (-2e-14, l + 2e-14)] {
            let (knots, ctrl) = a.bezier(lo, hi);
            let mut inner: Vec<f64> = knots.clone();
            inner.dedup();
            assert_eq!(inner.len(), 5, "{lo} {hi}: {knots:?}");
            assert!(inner.windows(2).all(|w| w[1] - w[0] > 1.0), "{knots:?}");
            assert_eq!(ctrl.len(), 9);
            for &(c, s, _) in &[ctrl[0], ctrl[8]] {
                assert!((c - 1.0).abs() < 1e-13 && s.abs() < 1e-13, "{c} {s}");
            }
        }
    }
}
