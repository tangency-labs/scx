// Written for solidcorex. Apache-2.0.
//! Parameter domains, and finite working ranges for parameters that have no end.
//!
//! An extent's ends are always finite ([`Extent1d`]). A curve or surface parameter can still
//! run without end (a line, a plane, a parabola) or repeat (a circle). [`ParamDomain`] says
//! which, one per direction ([`UvDomain`] for a surface), and holds only the ends it has.
//! Numeric work on a parameter with no end runs on a finite range,
//! [`ParamDomain::working`], picked by a named [`Clamp`] rule. The rule is stated where the
//! work is done, and no value marks a missing end.
//!
//! Upstream marks a missing end with a value and clamps with fixed constants (`SmMath.h`):
//!
//! | Rust                 | Upstream                                                        |
//! |----------------------|-----------------------------------------------------------------|
//! | [`Clamp::Sample`]    | `SM_BOUNDED_INFINITE_PARAM` (33), the half-size for sampling     |
//! | [`Clamp::Squared`]   | `SM_INFINITE_PARAMETER_SQRT` (1111.111 = √1234567), for kinds whose point grows as the square of the parameter |
//! | [`Clamp::Linear`]    | `SM_INFINITE_PARAMETER` (1234567) used as a bound (not a marker) |
//! | (none)               | `SM_INFINITE_PARAMETER` as an end marker, `SM_IS_INFINITE`       |
//! | [`ParamDomain`], [`UvDomain`] | `GetNaturalParamDomain`'s extent with marked ends, and the kind's periodicity flags |
//! | [`ParamDomain::working`] | `ApproximateUnbounded(center = 0, half)`                    |
//!
//! Deviations:
//! - The general bound is sized from the model ([`Reach`]), not fixed at 1234567. A fixed
//!   bound far larger than the part costs precision: solidcore #18922 found 3.4e-11 rounding
//!   on a plane copy sized at 1.2e6.
//! - [`Clamp::Squared`] takes the same [`Reach`] and clamps at its square root, rounded down so
//!   that the square of the half-width never exceeds the reach.
//! - A domain with no end is a variant, not an extent with marked ends: no arithmetic can
//!   reach a missing end, and a real end equal to the marker is not taken for one. A
//!   one-sided domain's working end saturates at `±f64::MAX` where upstream's overflows.

use crate::consts::EPS_REL;
use crate::extent1d::Extent1d;
use crate::extent2d::Extent2d;
use crate::extent3d::Extent3d;
use crate::interval::Ivl;
use crate::math::Point3;
use crate::vector2d::Point2;

/// How far a model reaches: a finite, positive length that a working range must cover.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Reach(f64);

impl Reach {
    /// The reach `r`, `None` unless `r` is finite and above zero.
    #[must_use]
    pub fn new(r: f64) -> Option<Self> {
        (r.is_finite() && r > 0.0).then_some(Self(r))
    }

    /// Twice the distance from `origin` to the farthest corner of `model`, so that a line
    /// through `origin` parameterised by arc length covers the whole box with room to spare.
    /// `None` when that distance is zero or not finite.
    #[must_use]
    pub fn covering(model: &Extent3d, origin: Point3) -> Option<Self> {
        let far = |lo: f64, hi: f64, o: f64| (o - lo).abs().max((hi - o).abs());
        let (lo, hi) = (model.min(), model.max());
        let d = crate::math::Vec3::new(
            far(lo.x, hi.x, origin.x),
            far(lo.y, hi.y, origin.y),
            far(lo.z, hi.z, origin.z),
        );
        Self::new(2.0 * d.length())
    }

    /// The length.
    #[must_use]
    pub const fn get(self) -> f64 {
        self.0
    }
}

/// A named rule for the finite half-width of a parameter range that has no end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Clamp {
    /// A fixed half-width of 33 for sampling an endless range (upstream
    /// `SM_BOUNDED_INFINITE_PARAM`): enough samples to see the shape, not a covering bound.
    Sample,
    /// A half-width of the reach itself, for a kind whose point moves linearly with the
    /// parameter (line, plane, cylinder along its axis).
    Linear(Reach),
    /// A half-width of the square root of the reach, for a kind whose point grows as the
    /// square of the parameter (parabola), so the evaluated point stays within the reach
    /// (upstream `SM_INFINITE_PARAMETER_SQRT`).
    Squared(Reach),
}

impl Clamp {
    /// The half-size for [`Clamp::Sample`] (upstream `SM_BOUNDED_INFINITE_PARAM`).
    pub const SAMPLE_HALF_WIDTH: f64 = 33.0;

    /// The finite, positive half-width this rule gives.
    #[must_use]
    pub fn half_width(self) -> f64 {
        match self {
            Self::Sample => Self::SAMPLE_HALF_WIDTH,
            Self::Linear(r) => r.get(),
            Self::Squared(r) => sqrt_down(r.get()),
        }
    }
}

/// The largest `h` with `h * h <= r` (rounded), for finite `r > 0`.
fn sqrt_down(r: f64) -> f64 {
    let mut h = r.sqrt();
    // `sqrt` is correctly rounded, so at most a step or two separates it from the bound.
    while h > 0.0 && h * h > r {
        h = f64::from_bits(h.to_bits() - 1);
    }
    h
}

/// The parameter range a curve or surface kind defines in one direction.
///
/// Every value is valid by construction: the variants that carry numbers are
/// `#[non_exhaustive]`, so outside this crate they are made only through the checked
/// constructors ([`ParamDomain::periodic`], [`ParamDomain::at_least`],
/// [`ParamDomain::at_most`]) and matched with `..`. An [`Extent1d`] is already valid, so
/// [`ParamDomain::Bounded`] is built directly.
///
/// The domain holds no end it does not have: an endless direction is a variant, not a value.
/// Numeric work that needs finite ends asks for them with [`ParamDomain::working`] and names
/// the [`Clamp`] rule it uses.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ParamDomain {
    /// A closed direction that repeats every `period` (finite, above zero); one period starts
    /// at `base` (finite), and `base + period` is finite.
    #[non_exhaustive]
    Periodic {
        /// The period.
        period: f64,
        /// Where the period the kind reports starts.
        base: f64,
    },
    /// A range with both ends.
    Bounded(Extent1d),
    /// From `from` (finite) without an upper end.
    #[non_exhaustive]
    AtLeast {
        /// The lower end.
        from: f64,
    },
    /// Up to `to` (finite) without a lower end.
    #[non_exhaustive]
    AtMost {
        /// The upper end.
        to: f64,
    },
    /// No end on either side.
    Unbounded,
}

impl ParamDomain {
    /// One turn of an angle in radians: period `2 pi` from 0 (a circle's, an ellipse's, a
    /// surface of revolution's u).
    pub const TURN: Self = Self::Periodic {
        period: crate::math::TWO_PI,
        base: 0.0,
    };

    /// A periodic direction, `None` unless `period` is finite and above zero, `base` is
    /// finite and `base + period` is finite.
    #[must_use]
    pub fn periodic(period: f64, base: f64) -> Option<Self> {
        let ok =
            period.is_finite() && period > 0.0 && base.is_finite() && (base + period).is_finite();
        ok.then_some(Self::Periodic { period, base })
    }

    /// A direction from `from` upward, `None` unless `from` is finite.
    #[must_use]
    pub fn at_least(from: f64) -> Option<Self> {
        from.is_finite().then_some(Self::AtLeast { from })
    }

    /// A direction up to `to`, `None` unless `to` is finite.
    #[must_use]
    pub fn at_most(to: f64) -> Option<Self> {
        to.is_finite().then_some(Self::AtMost { to })
    }

    /// Whether `x` lies in the direction's own range: any `x` in a periodic or endless
    /// direction, else between its ends (ends included).
    #[must_use]
    pub fn holds(&self, x: f64) -> bool {
        match *self {
            Self::Bounded(e) => e.min() <= x && x <= e.max(),
            Self::AtLeast { from } => x >= from,
            Self::AtMost { to } => x <= to,
            Self::Periodic { .. } | Self::Unbounded => true,
        }
    }

    /// The domain of the parameter negated, `t -> -t`: each end negated and the sides
    /// swapped, a period's start moved to `-(base + period)`. Negation rounds
    /// nothing, so an end is exact, but a period's start has the rounding of that sum.
    /// Every end stays finite, but for a period that starts at `-f64::MAX`: its new end
    /// can overflow.
    #[must_use]
    pub fn negated(self) -> Self {
        match self {
            Self::Periodic { period, base } => Self::Periodic {
                period,
                base: -(base + period),
            },
            Self::Bounded(e) => Self::Bounded(e.negated()),
            Self::AtLeast { from } => Self::AtMost { to: -from },
            Self::AtMost { to } => Self::AtLeast { from: -to },
            Self::Unbounded => Self::Unbounded,
        }
    }

    /// The range of one period, for a periodic direction.
    #[must_use]
    pub fn period(&self) -> Option<f64> {
        match *self {
            Self::Periodic { period, .. } => Some(period),
            _ => None,
        }
    }

    /// The whole periods `t` lies from the base period: the `k` that puts `t - k·period` in
    /// `[base, base + period]`, up to a rounding at either end (where the two ends are one
    /// parameter). `None` for a direction that is not periodic, or `t` not finite.
    ///
    /// This is true to `2^51` periods from the base. Further out the quotient rounds by more
    /// than the one step below corrects, and `t - k·period` can be many periods off.
    ///
    /// `floor((t - base) / period)` alone is one copy off where the quotient rounds across
    /// a whole number (PF2736 review: period 0.7, `t` = 3.4999999999999996 lies 1.8e-16
    /// below 5 * 0.7, yet `t / 0.7` rounds to 5); `t` moved by it, rounded down, says which
    /// way, and one step takes it back.
    #[must_use]
    pub fn turns(&self, t: f64) -> Option<f64> {
        let Self::Periodic { period, base } = *self else {
            return None;
        };
        if !t.is_finite() {
            return None;
        }
        let k = ((t - base) / period).floor();
        let at = shift(t, k, period, f64::next_down);
        Some(if at < base {
            k - 1.0
        } else if at >= base + period {
            k + 1.0
        } else {
            k
        })
    }

    /// `x` moved back by `turns` whole periods: each end exact where neither the product nor the
    /// difference rounds, else rounded outward, so it holds every parameter of `x` so moved. A
    /// rounded end can stand a step or two out even where the exact difference is an `f64`. `x`
    /// itself for no turn and in a direction that is not periodic; the whole line where an end is
    /// not finite.
    #[must_use]
    pub fn turned_back(&self, x: Ivl, turns: f64) -> Ivl {
        let Self::Periodic { period, .. } = *self else {
            return x;
        };
        if turns == 0.0 {
            return x;
        }
        let lo = shift(x.lo, turns, period, f64::next_down);
        let hi = shift(x.hi, turns, period, f64::next_up);
        if lo.is_finite() && hi.is_finite() {
            Ivl::new(lo, hi)
        } else {
            Ivl::whole()
        }
    }

    /// `t` moved back by `turns` whole periods, to a rounding of its exact place: the one value
    /// of [`ParamDomain::turned_back`] of `t`, which holds it, as [`ParamDomain::wrapped`] does. A
    /// point read there lies in what is enclosed over them, however many periods away `t` is
    /// (`t - turns * period` in `f64` is off by the product's rounding). `t` itself for no turn
    /// and in a direction that is not periodic.
    #[must_use]
    pub fn turned_to(&self, t: f64, turns: f64) -> f64 {
        match *self {
            Self::Periodic { period, .. } if turns != 0.0 => shift(t, turns, period, |x| x),
            _ => t,
        }
    }

    /// The range `[lo, hi]` of a periodic direction moved by whole periods into the one
    /// from its `base`: the whole period when the range spans one or starts too far out for its
    /// turns to be counted (`2^51` periods from the base), else the range shifted,
    /// split in two where it runs over the period's end, each end rounded outward and kept
    /// within the period. `None` for a direction that is not periodic, a range already in
    /// the period, or one not finite.
    ///
    /// The parts hold every parameter of the range taken into the period, so an enclosure
    /// of a periodic kind over them holds its values over the range. Where the range is
    /// shifted, the first part is the range moved by [`ParamDomain::turns`] of `lo` periods,
    /// the second by one more.
    #[must_use]
    pub fn wrapped(&self, lo: f64, hi: f64) -> Option<Vec<(f64, f64)>> {
        let Self::Periodic { period, base } = *self else {
            return None;
        };
        let end = base + period;
        if !(lo.is_finite() && hi.is_finite()) || (base <= lo && hi <= end) {
            return None;
        }
        // A count of turns this far out can be wrong, and the parts would miss the range.
        if hi - lo >= period || (lo - base).abs() >= FURTHEST_TURNS * period {
            return Some(vec![(base, end)]);
        }
        let k = self.turns(lo)?;
        let (a, b) = (
            shift(lo, k, period, f64::next_down),
            shift(hi, k, period, f64::next_up),
        );
        let a = a.clamp(base, end);
        Some(if b <= end {
            vec![(a, b.max(a))]
        } else {
            vec![
                (a, end),
                (base, shift(b, 1.0, period, f64::next_up).clamp(base, end)),
            ]
        })
    }

    /// The range `[lo, hi]` of a direction that has a cut (a closed net's, at `base`), without
    /// what its ends pass the cut by only a rounding: a range that is an enclosure of one
    /// ending at the cut is grown past it, and read over it would take in the spans beyond.
    /// A range that runs on past the cut by more than that rounding ([`cut_rounding`]), and any
    /// range of a direction with no period, is as given.
    #[must_use]
    pub fn up_to_cut(&self, lo: f64, hi: f64) -> (f64, f64) {
        let Self::Periodic { period, base } = *self else {
            return (lo, hi);
        };
        let end = base + period;
        let at = |cut: f64, past: f64, x: f64| {
            if 0.0 < past && past <= cut_rounding(period, cut) {
                cut
            } else {
                x
            }
        };
        (at(base, base - lo, lo), at(end, hi - end, hi))
    }

    /// A finite range to work on, for half-width `h = rule.half_width()`:
    /// - a bounded direction: its range;
    /// - a periodic direction: the period from `base`;
    /// - no end: `[-h, h]`;
    /// - from `a`: `[a, a + 2h]` when `a > -h`, else `[-h, h]`;
    /// - up to `b`: `[b - 2h, b]` when `b < h`, else `[-h, h]`.
    ///
    /// A one-sided range is a window `2h` wide at its end, or the window about the parameter
    /// origin when that window lies inside the domain: the origin is where the kind is
    /// placed, so `[-h, h]` is the part a [`Reach`] measured from it covers. An end beyond
    /// the `f64` range saturates at `±f64::MAX`.
    ///
    /// Upstream: `ApproximateUnbounded(center = 0, half)` on the extent with
    /// `SM_INFINITE_PARAMETER` marking the missing ends.
    #[must_use]
    pub fn working(&self, rule: Clamp) -> Extent1d {
        let h = rule.half_width();
        let sat = |x: f64| x.clamp(-f64::MAX, f64::MAX);
        let (min, max) = match *self {
            Self::Bounded(e) => return e,
            Self::Periodic { period, base } => (base, base + period),
            Self::AtLeast { from } if from > -h => (from, sat(from + 2.0 * h)),
            Self::AtMost { to } if to < h => (sat(to - 2.0 * h), to),
            // No end, or the window about the origin lies inside the domain.
            Self::Unbounded | Self::AtLeast { .. } | Self::AtMost { .. } => (-h, h),
        };
        Extent1d::from_ordered(min, max)
    }
}

/// The periods from the base from which [`ParamDomain::wrapped`] gives the whole period, `2^51`:
/// nearer, the quotient that counts them is off by less than the one step that
/// [`ParamDomain::turns`] corrects. A range whose count is up to `2^50` is always shifted, so a
/// caller that takes no more turns than that can pair the parts with the copies they are on.
const FURTHEST_TURNS: f64 = 2_251_799_813_685_248.0;

/// How far past a closed direction's cut at `at` an end that is on it may stand by rounding: a
/// share of the turn no length is told by, and a few roundings of the parameter itself.
///
/// Row PF9314: a share of where the cut lies is no rounding where the knots start far out: with
/// `period` 4 from `2^30` it took off 1e-3, a strip of the surface and the crossings on it.
#[must_use]
pub fn cut_rounding(period: f64, at: f64) -> f64 {
    EPS_REL * period + 4.0 * f64::EPSILON * at.abs()
}

/// `x - k·period`, exact when the product and difference are (a range ending on a knot then
/// stays on it, so its box takes no neighbouring span), else rounded outward by `out`.
///
/// The exact value is `s + e2 - e1` (`k·period = kp + e1`, `x - kp = s + e2`). The product's
/// error `e1` is up to half a rounding of `k·period`, many of the result's when `x` lies
/// copies away, so it is added back, not only stepped past (PF2736 review: lo = -28.00000000000001
/// shifted 41 periods of 0.7 came out 1e-15 above its exact place). The two corrections and
/// the sum round by under one rounding of the result together; `out` is taken twice.
fn shift(x: f64, k: f64, period: f64, out: fn(f64) -> f64) -> f64 {
    let (kp, e1) = crate::eft::two_prod(k, period);
    let (s, e2) = crate::eft::two_sum(x, -kp);
    if e1 == 0.0 && e2 == 0.0 {
        s
    } else {
        out(out(s + (e2 - e1)))
    }
}

/// The parameter domain of a surface: one [`ParamDomain`] per direction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UvDomain {
    /// The `u` direction.
    pub u: ParamDomain,
    /// The `v` direction.
    pub v: ParamDomain,
}

impl UvDomain {
    /// The domain `u × v`.
    #[must_use]
    pub const fn new(u: ParamDomain, v: ParamDomain) -> Self {
        Self { u, v }
    }

    /// [`ParamDomain::working`] in each direction, each under its own rule (a kind may grow
    /// linearly in one direction and as a square in the other).
    #[must_use]
    pub fn working(&self, u: Clamp, v: Clamp) -> Extent2d {
        Extent2d::from_intervals(self.u.working(u), self.v.working(v))
    }

    /// `uv` held in the domain's bounded ends.
    #[must_use]
    pub fn held(&self, uv: Point2) -> Point2 {
        let hold = |d: &ParamDomain, x: f64| match d {
            ParamDomain::Bounded(e) => x.clamp(e.min(), e.max()),
            _ => x,
        };
        Point2::new(hold(&self.u, uv.x), hold(&self.v, uv.y))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_base::hash::Rng;

    /// A parameter moved back lies in the range [`ParamDomain::wrapped`] moves about it, at a
    /// period with no exact double and up to `2^36 + 1` turns away.
    #[test]
    fn a_parameter_turned_back_lies_in_its_wrapped_range() {
        let d = ParamDomain::periodic(1.1, 0.0).unwrap();
        for turns in [1.0, 41.0, 4097.0, 68_719_476_737.0] {
            for u in [turns * 1.1 + 0.125, 0.7 - turns * 1.1] {
                let at = d.turned_to(u, d.turns(u).unwrap());
                let parts = d.wrapped(u, u.next_up()).unwrap();
                assert!(parts.iter().any(|&(a, b)| a <= at && at <= b), "{u}: {at}");
                let held = d.turned_back(Ivl::from(u), d.turns(u).unwrap());
                assert!(held.lo <= at && at <= held.hi && held.hi - held.lo < 1e-15);
            }
        }
        assert_eq!(d.turned_to(0.5, 0.0), 0.5);
    }

    #[test]
    fn holds_reads_each_kind_of_direction() {
        let b = ParamDomain::Bounded(Extent1d::new(1.0, 2.0).unwrap());
        assert!(b.holds(1.0) && b.holds(1.5) && b.holds(2.0));
        assert!(!b.holds(0.999) && !b.holds(2.001) && !b.holds(f64::NAN));
        let lo = ParamDomain::at_least(1.0).unwrap();
        assert!(lo.holds(1.0) && lo.holds(1e300) && !lo.holds(0.5));
        let hi = ParamDomain::at_most(1.0).unwrap();
        assert!(hi.holds(1.0) && hi.holds(-1e300) && !hi.holds(1.5));
        assert!(ParamDomain::TURN.holds(-100.0) && ParamDomain::Unbounded.holds(1e300));
    }

    #[test]
    fn wrapped_takes_a_range_into_the_period() {
        let d = ParamDomain::periodic(1.0, 0.0).unwrap();
        // In the period, not periodic, or not finite: nothing to do.
        assert_eq!(d.wrapped(0.25, 0.75), None);
        assert_eq!(ParamDomain::Unbounded.wrapped(2.0, 3.0), None);
        assert_eq!(d.wrapped(f64::NAN, 0.5), None);
        // A period or more: the whole period.
        assert_eq!(d.wrapped(-0.5, 0.75), Some(vec![(0.0, 1.0)]));
        // Shifted whole: the ends rounded outward, the base copy held.
        let one = d.wrapped(1.25, 1.5).unwrap();
        assert_eq!(one.len(), 1);
        let (a, b) = one[0];
        assert!(a <= 0.25 && 0.5 <= b && b - a < 0.25 + 1e-12);
        // Across the end: split in two, each in the period.
        let two = d.wrapped(0.875, 1.125).unwrap();
        assert_eq!(two.len(), 2);
        assert!(two[0].0 <= 0.875 && two[0].1 == 1.0);
        assert!(two[1].0 == 0.0 && 0.125 <= two[1].1);
    }

    #[test]
    fn wrapped_gives_the_whole_period_for_a_range_too_far_out() {
        // The old count was turns off here: both ranges came out as the point 0, which is
        // not where their one parameter lies (4.59 and 0.17).
        let tau = crate::math::TWO_PI;
        let whole = Some(vec![(0.0, tau)]);
        assert_eq!(ParamDomain::TURN.wrapped(1e19, 1e19), whole);
        assert_eq!(ParamDomain::TURN.wrapped(-1e18, -1e18), whole);
        // From `2^51` periods on, on either side of the base; still shifted just before.
        assert_eq!(FURTHEST_TURNS, (1_u64 << 51) as f64);
        for base in [0.0, 3.0] {
            let d = ParamDomain::periodic(1.0, base).unwrap();
            let whole = Some(vec![(base, base + 1.0)]);
            for far in [base + FURTHEST_TURNS, base - FURTHEST_TURNS] {
                assert_eq!(d.wrapped(far, far + 0.25), whole);
                let near = far - 0.5 * (far - base).signum();
                assert_ne!(d.wrapped(near, near + 0.25), whole);
            }
        }
        // Where the distance or the count overflows.
        let d = ParamDomain::periodic(1e-300, 0.0).unwrap();
        assert_eq!(d.wrapped(1e308, 1e308), Some(vec![(0.0, 1e-300)]));
        let d = ParamDomain::periodic(1.0, 1e300).unwrap();
        assert_eq!(
            d.wrapped(-f64::MAX, -f64::MAX),
            Some(vec![(1e300, 1e300 + 1.0)])
        );
    }

    #[test]
    fn wrapped_shifts_a_range_across_the_cut_at_the_furthest_copy() {
        let d = ParamDomain::periodic(1.0, 0.0).unwrap();
        let furthest = (1_u64 << 50) as f64;
        for turns in [furthest, -furthest] {
            let (lo, hi) = (turns + 0.75, turns + 1.25);
            assert_eq!(d.turns(lo), Some(turns));
            assert_eq!(d.wrapped(lo, hi), Some(vec![(0.75, 1.0), (0.0, 0.25)]));
        }
    }

    /// `x` taken into the period by whole periods, to a rounding or two: `x - base` split
    /// into its rounded value and error (`two_sum`), the rounded value's remainder exact
    /// (`rem_euclid` is `fmod`, then one rounded add when negative), the error added back.
    fn home(d: ParamDomain, x: f64) -> f64 {
        let ParamDomain::Periodic { period, base } = d else {
            unreachable!()
        };
        let (q, e) = crate::eft::two_sum(x, -base);
        let r = q.rem_euclid(period) + e;
        let r = if r < 0.0 {
            r + period
        } else if r >= period {
            r - period
        } else {
            r
        };
        base + r
    }

    /// Whether a part holds `x` to two roundings of it (what `home` may be off by; a copy
    /// off, or a shift off by its product's error, is many more); a cut itself may be held
    /// at either end of the period, the two ends being one parameter.
    fn holds(d: ParamDomain, parts: &[(f64, f64)], x: f64) -> bool {
        let ParamDomain::Periodic { period, base } = d else {
            unreachable!()
        };
        let end = base + period;
        let slack = 2.0 * (x.abs().next_up() - x.abs()).max(end.abs().next_up() - end.abs());
        let on = |x: f64| parts.iter().any(|&(a, b)| a - slack <= x && x <= b + slack);
        on(x) || (x - base <= slack && on(end)) || (end - x <= slack && on(base))
    }

    #[test]
    fn wrapped_keeps_a_range_start_just_below_a_copys_cut() {
        // PF2736 review: lo / 0.7 rounds to 5, but lo lies 1.8e-16 below 5 * 0.7, so it is
        // read at the period's end. The old floor put it at -4e-16, clamped it to 0 and
        // dropped the end side: wrapped(lo, 3.6) was [(0, 0.1)].
        let d = ParamDomain::periodic(0.7, 0.0).unwrap();
        let lo = 3.499_999_999_999_999_6_f64;
        assert_eq!((lo / 0.7).floor(), 5.0);
        let parts = d.wrapped(lo, 3.6).unwrap();
        assert_eq!(parts.len(), 2, "{parts:?}");
        assert!(parts[0].0 <= home(d, lo) && parts[0].1 == 0.7, "{parts:?}");
        assert!(parts[1].0 == 0.0 && home(d, 3.6) <= parts[1].1, "{parts:?}");
        // The parts stay as narrow as the range, give or take a rounding.
        assert!(parts[0].1 - parts[0].0 + parts[1].1 - parts[1].0 < 3.6 - lo + 1e-14);
    }

    #[test]
    fn wrapped_holds_both_ends_of_ranges_about_every_cut() {
        // Ranges starting and ending a few roundings either side of copies' cuts, for
        // periods and bases that do not divide evenly: both ends' readings are held.
        for (period, base) in [
            (0.7, 0.0),
            (0.3, 0.3),
            (0.3, -0.2),
            (crate::math::TWO_PI, 0.0),
        ] {
            let d = ParamDomain::periodic(period, base).unwrap();
            for n in -40..200_i32 {
                let cut = base + f64::from(n) * period;
                let mut x = cut;
                for _ in 0..3 {
                    x = x.next_down();
                }
                for _ in 0..7 {
                    for w in [1e-9, 0.1 * period, 0.9 * period] {
                        for (lo, hi) in [(x, x + w), (x - w, x)] {
                            let Some(parts) = d.wrapped(lo, hi) else {
                                continue;
                            };
                            for e in [lo, hi] {
                                assert!(
                                    holds(d, &parts, home(d, e)),
                                    "period {period} base {base}: wrapped({lo:?}, {hi:?}) = \
                                     {parts:?} misses {e:?} (read at {:?})",
                                    home(d, e)
                                );
                            }
                        }
                    }
                    x = x.next_up();
                }
            }
        }
    }

    #[test]
    fn a_range_ends_at_the_cut_it_passes_by_a_rounding() {
        let d = ParamDomain::periodic(2.0, 1.0).unwrap();
        assert_eq!(
            d.up_to_cut(1.0f64.next_down(), 3.0f64.next_up()),
            (1.0, 3.0)
        );
        // Inside, and past the cut for good.
        assert_eq!(d.up_to_cut(1.5, 2.5), (1.5, 2.5));
        assert_eq!(d.up_to_cut(0.5, 2.5), (0.5, 2.5));
        assert_eq!(d.up_to_cut(2.5, 3.5), (2.5, 3.5));
        let open = ParamDomain::Bounded(Extent1d::new(1.0, 3.0).unwrap());
        assert_eq!(open.up_to_cut(0.5, 3.5), (0.5, 3.5));
        // Row PF9314: far out, a strip many roundings wide is no rounding.
        let b = 1_073_741_824.0;
        let far = ParamDomain::periodic(4.0, b).unwrap();
        let (lo, hi) = (b - 1.0 / 2048.0, b + 4.0 + 1.0 / 2048.0);
        assert_eq!(far.up_to_cut(lo, b + 1.0), (lo, b + 1.0));
        assert_eq!(far.up_to_cut(b + 3.0, hi), (b + 3.0, hi));
        assert_eq!(
            far.up_to_cut(b.next_down(), (b + 4.0).next_up()),
            (b, b + 4.0)
        );
    }

    #[test]
    fn reach_is_finite_and_positive() {
        assert_eq!(Reach::new(0.0), None);
        assert_eq!(Reach::new(-1.0), None);
        assert_eq!(Reach::new(f64::INFINITY), None);
        assert_eq!(Reach::new(f64::NAN), None);
        assert_eq!(Reach::new(2.5).map(Reach::get), Some(2.5));
    }

    #[test]
    fn reach_covers_the_model_box() {
        let b = Extent3d::from_bounds(-1.0, 0.0, 2.0, 3.0, 4.0, 2.0).unwrap();
        let r = Reach::covering(&b, Point3::new(0.0, 0.0, 0.0)).unwrap();
        // Farthest corner (3, 4, 2): distance √29.
        assert_eq!(r.get(), 2.0 * 29.0_f64.sqrt());
        let point = Extent3d::from_point(Point3::new(1.0, 1.0, 1.0)).unwrap();
        assert_eq!(Reach::covering(&point, Point3::new(1.0, 1.0, 1.0)), None);
    }

    #[test]
    fn sample_keeps_the_pin_half_size() {
        assert_eq!(Clamp::Sample.half_width(), 33.0);
    }

    #[test]
    fn pin_squared_bound_is_the_root_of_its_linear_bound() {
        // Upstream's 1111.111 is √1234567 truncated; the rule gives the exact root rounded down.
        let r = Reach::new(1_234_567.0).unwrap();
        let h = Clamp::Squared(r).half_width();
        assert!((h - 1111.111).abs() < 1e-3);
        assert!(h * h <= r.get());
        assert_eq!(Clamp::Linear(r).half_width(), 1_234_567.0);
    }

    /// Property: for any reach, the squared rule's half-width squares to at most the reach and
    /// sits within two steps below the rounded root; the linear rule is the reach itself.
    #[test]
    fn clamp_rules_hold_for_random_reaches() {
        let mut rng = Rng::new(0x5eed_c1a3);
        for _ in 0..20_000 {
            // Reaches across 1e-300 .. 1e300.
            let e = rng.next_signed_unit() * 300.0;
            let m = 1.0 + rng.next_f64();
            let r = m * crate::fmath::powf(10.0, e);
            let Some(reach) = Reach::new(r) else { continue };
            let h = Clamp::Squared(reach).half_width();
            assert!(h.is_finite() && h > 0.0, "{r}");
            assert!(h * h <= r, "{r}: {h}");
            assert!(
                r.sqrt().to_bits() - h.to_bits() <= 2,
                "{r}: {h} is too far below the root"
            );
            assert_eq!(Clamp::Linear(reach).half_width(), r);
        }
    }

    /// Property: every rule's half-width is finite and positive, so a working range built from
    /// it is a valid extent.
    #[test]
    fn half_widths_are_finite_and_positive() {
        for r in [f64::MIN_POSITIVE, 1e-12, 1.0, 1e12, f64::MAX] {
            let reach = Reach::new(r).unwrap();
            for c in [Clamp::Sample, Clamp::Linear(reach), Clamp::Squared(reach)] {
                let h = c.half_width();
                assert!(h.is_finite() && h > 0.0, "{c:?}");
            }
        }
    }

    #[test]
    fn domain_constructors_refuse_ends_that_are_not_finite() {
        assert_eq!(ParamDomain::at_least(f64::INFINITY), None);
        assert_eq!(ParamDomain::at_most(f64::NAN), None);
        assert_eq!(
            ParamDomain::at_least(-2.0),
            Some(ParamDomain::AtLeast { from: -2.0 })
        );
        assert_eq!(ParamDomain::periodic(0.0, 0.0), None);
        assert_eq!(ParamDomain::periodic(-1.0, 0.0), None);
        assert_eq!(ParamDomain::periodic(f64::INFINITY, 0.0), None);
        assert_eq!(ParamDomain::periodic(1.0, f64::NAN), None);
        assert_eq!(ParamDomain::periodic(f64::MAX, f64::MAX), None);
        let p = ParamDomain::periodic(core::f64::consts::TAU, 1.0).unwrap();
        assert_eq!(p.period(), Some(core::f64::consts::TAU));
        assert_eq!(ParamDomain::Unbounded.period(), None);
    }

    #[test]
    fn working_ranges_follow_the_window_rule() {
        let w = |d: ParamDomain| {
            let e = d.working(Clamp::Sample);
            (e.min(), e.max())
        };
        assert_eq!(w(ParamDomain::Unbounded), (-33.0, 33.0));
        assert_eq!(w(ParamDomain::AtLeast { from: 5.0 }), (5.0, 71.0));
        assert_eq!(w(ParamDomain::AtLeast { from: -40.0 }), (-33.0, 33.0));
        assert_eq!(w(ParamDomain::AtMost { to: -5.0 }), (-71.0, -5.0));
        assert_eq!(w(ParamDomain::AtMost { to: 40.0 }), (-33.0, 33.0));
        let b = Extent1d::new(-1e9, 2.0).unwrap();
        assert_eq!(w(ParamDomain::Bounded(b)), (-1e9, 2.0));
        let p = ParamDomain::periodic(4.0, -1.0).unwrap();
        assert_eq!(w(p), (-1.0, 3.0));
        // The window's far end saturates at the end of the `f64` range.
        let huge = Clamp::Linear(Reach::new(f64::MAX).unwrap());
        let e = ParamDomain::AtLeast { from: 1.0 }.working(huge);
        assert_eq!((e.min(), e.max()), (1.0, f64::MAX));
        let e = ParamDomain::AtMost { to: -1.0 }.working(huge);
        assert_eq!((e.min(), e.max()), (-f64::MAX, -1.0));
    }

    #[test]
    fn surface_domains_take_a_rule_per_direction() {
        let d = UvDomain::new(
            ParamDomain::periodic(2.0, 0.0).unwrap(),
            ParamDomain::Unbounded,
        );
        let r = Clamp::Linear(Reach::new(10.0).unwrap());
        let e = d.working(Clamp::Sample, r);
        let (lo, hi) = (e.min(), e.max());
        assert_eq!([lo.x, lo.y, hi.x, hi.y], [0.0, -10.0, 2.0, 10.0]);
    }

    /// Property: every domain's working range, under every rule, is a valid finite extent
    /// that lies in the domain and holds the domain's finite end.
    #[test]
    fn working_ranges_are_valid_for_random_domains() {
        let mut rng = Rng::new(0x5eed_d0a1);
        let wide = |rng: &mut Rng| {
            let e = rng.next_signed_unit() * 300.0;
            rng.next_signed_unit() * crate::fmath::powf(10.0, e)
        };
        for _ in 0..20_000 {
            let (a, b) = (wide(&mut rng), wide(&mut rng));
            let Some(reach) = Reach::new(wide(&mut rng).abs()) else {
                continue;
            };
            let domains = [
                Some(ParamDomain::Unbounded),
                ParamDomain::at_least(a),
                ParamDomain::at_most(a),
                Extent1d::spanning(a, b).map(ParamDomain::Bounded),
                ParamDomain::periodic(b.abs(), a),
            ];
            for d in domains.into_iter().flatten() {
                for c in [Clamp::Sample, Clamp::Linear(reach), Clamp::Squared(reach)] {
                    let e = d.working(c);
                    let (lo, hi) = (e.min(), e.max());
                    assert!(lo.is_finite() && hi.is_finite() && lo <= hi, "{d:?} {c:?}");
                    match d {
                        ParamDomain::AtLeast { from } => assert!(lo >= from, "{d:?} {c:?}"),
                        ParamDomain::AtMost { to } => assert!(hi <= to, "{d:?} {c:?}"),
                        ParamDomain::Bounded(x) => assert_eq!(e, x),
                        _ => {}
                    }
                    if let ParamDomain::AtLeast { from } = d {
                        assert!(lo == from || (lo..=hi).contains(&0.0), "{d:?} {c:?}");
                    }
                }
            }
        }
    }
}
