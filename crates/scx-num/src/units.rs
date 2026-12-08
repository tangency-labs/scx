// Written for solidcorex (docs/09-tolerances.md §7.1): the tolerance newtypes. The
// scalar tolerance functions of `tol` read them in place of solidcore's `Tolerances`.
// Then the zone, section and approximation tolerances moved onto `Resolution` as
// `Length`s (`zone`, `xsect`, `approx`; `length` became `zone`), and the `mm`/`from_mm`
// shortcuts on `Accuracy` and `Resolution` went, so `f64` meets a length only at
// `Length::from_mm` and `Length::mm`.
//! Typed lengths and tolerances.
//!
//! [`Length`] is a length in millimetres. [`Accuracy`] (per entity: a proved bound on
//! how far the stored entity lies from the one it stands for) and [`Resolution`] (per
//! operation: how close two things must be to count as one) both wrap a length and are
//! distinct types, with no arithmetic between them except [`coincident`].
//! [`ParamTol`] is a tolerance in a curve's or surface's parameter space. The glossary
//! (`docs/08-glossary.md`) gives each word its one meaning.
//!
//! Every field is private: a [`Resolution`] is above 0 and finite, an [`Accuracy`] at
//! least 0 and finite, by construction, so no reader checks again. Angle tolerances are
//! named constants ([`crate::consts::PARALLEL_ANGLE_RAD`]), not a type.
//!
//! # Where a length meets `f64`
//!
//! A tolerance is typed from where it is made to where it is compared: a [`Resolution`]
//! gives its zone, section and approximation tolerances as [`Length`]s
//! ([`Resolution::zone`], [`Resolution::xsect`], [`Resolution::approx`]), and sums,
//! maxima and scalings of tolerances stay [`Length`]. Geometry (coordinates, distances,
//! sizes, scaled zeros) stays `f64`. The two meet in one place only:
//! [`Length::from_mm`] in and [`Length::mm`] out, with no `From`, `Deref` or
//! `mm()` on the tolerance types. A predicate that compares a distance against a
//! tolerance (`crate::tol::within_coincidence_tol`, `crate::tol::is_degenerate`) calls
//! `mm()` at the comparison; a caller that feeds a tolerance into `f64` arithmetic calls
//! it where the arithmetic starts.

use core::ops::{Add, Div, Mul, Sub};

/// A length, in millimetres. Any `f64`, a signed distance included; the tolerance
/// types above it hold the checked ones.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default)]
pub struct Length(f64);

/// Per entity: a proved upper bound on how far the stored entity lies from the exact
/// entity it stands for. A length, at least 0 and finite.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default)]
pub struct Accuracy(Length);

/// Per operation: how close two things must be for the operation to treat them as one.
/// A length, above 0 and finite.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Resolution(Length);

/// A tolerance in parameter space (a curve's `t`, a surface's `u` or `v`).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default)]
pub struct ParamTol(f64);

impl Length {
    /// No length.
    pub const ZERO: Self = Self(0.0);

    /// `mm` millimetres.
    #[must_use]
    pub const fn from_mm(mm: f64) -> Self {
        Self(mm)
    }

    /// The length in millimetres.
    #[must_use]
    pub const fn mm(self) -> f64 {
        self.0
    }

    /// The larger of two lengths (`f64::max`: a NaN gives way to the other).
    #[must_use]
    pub fn max(self, other: Self) -> Self {
        Self(self.0.max(other.0))
    }

    /// The length's size, `|self|`.
    #[must_use]
    pub fn abs(self) -> Self {
        Self(self.0.abs())
    }
}

impl Add for Length {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self(self.0 + rhs.0)
    }
}

impl Sub for Length {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self(self.0 - rhs.0)
    }
}

impl Mul<f64> for Length {
    type Output = Self;
    fn mul(self, rhs: f64) -> Self {
        Self(self.0 * rhs)
    }
}

impl Div<f64> for Length {
    type Output = Self;
    fn div(self, rhs: f64) -> Self {
        Self(self.0 / rhs)
    }
}

impl Accuracy {
    /// Exact: the stored entity is the one it stands for.
    pub const ZERO: Self = Self(Length::ZERO);

    /// The accuracy `bound`, if it is one: finite and at least 0 (`-0` is read as `0`).
    /// A NaN, an infinite or a negative bound is not an accuracy.
    #[must_use]
    pub fn new(bound: Length) -> Option<Self> {
        let b = bound.mm();
        (b.is_finite() && b >= 0.0).then(|| Self(Length(b.abs())))
    }

    /// The bound itself, as a length. Kernel code decides through the methods below
    /// instead; `cargo xtask lint` holds each crate's count of calls from rising
    /// (`xtask/accuracy-reveals.txt`).
    #[must_use]
    pub const fn reveal_length(self) -> Length {
        self.0
    }

    /// The accuracy `mm` millimetres, kept a bound: a NaN or infinite value is the largest
    /// finite bound (nothing is then known), a negative one is exact.
    fn kept(mm: f64) -> Self {
        if mm.is_nan() || mm == f64::INFINITY {
            Self(Length(f64::MAX))
        } else if mm > 0.0 {
            Self(Length(mm))
        } else {
            Self::ZERO
        }
    }

    /// The accuracy of the operation's tolerance `zone` (a resolution's zone, section or
    /// approximation length) read as a bound: what a place within it is taken to be.
    #[must_use]
    pub fn of_zone(zone: Length) -> Self {
        Self::kept(zone.0)
    }

    /// The coarser of two accuracies: the bound of a thing known to both (`f64::max`).
    #[must_use]
    pub fn max(self, other: Self) -> Self {
        Self(self.0.max(other.0))
    }

    /// The bound scaled by `factor` (at least 0): a margin stated as a multiple of it.
    #[must_use]
    pub fn scaled(self, factor: f64) -> Self {
        Self::kept(self.0.0 * factor)
    }

    /// The bound as an angle, in radians, seen from `radius` away: how far a direction
    /// to a place this accurate may turn.
    #[must_use]
    pub fn angle_at(self, radius: Length) -> f64 {
        self.0.0 / radius.0
    }

    /// Whether a distance `d` lies within the bound (`d <= bound`): two places `d` apart
    /// are one place at this accuracy. A NaN distance is not covered.
    #[must_use]
    pub fn covers(self, d: Length) -> bool {
        d.0 <= self.0.0
    }

    /// Whether the bound is larger than `d` (`bound > d`): this accuracy is too coarse to
    /// tell apart things `d` apart.
    #[must_use]
    pub fn exceeds(self, d: Length) -> bool {
        self.0.0 > d.0
    }

    /// Whether `d` lies past the bound (`d > bound`): things `d` apart are distinct at
    /// this accuracy. A NaN distance is neither covered nor past.
    #[must_use]
    pub fn short_of(self, d: Length) -> bool {
        d.0 > self.0.0
    }

    /// Whether this accuracy is finer (a smaller bound) than `other`.
    #[must_use]
    pub fn finer_than(self, other: Self) -> bool {
        self.0.0 < other.0.0
    }

    /// Whether an interval of `width` (a bracket's or a search's) has settled to this
    /// accuracy: its width is within the bound.
    #[must_use]
    pub fn settled(self, width: Length) -> bool {
        width.0 <= self.0.0
    }

    /// The low end of the range a value measured as `x` to this accuracy may stand for
    /// (`x - bound`). It is an end of that value's possible range, to compare with the
    /// end of another range, not a number to branch on alone. `cargo xtask lint` counts
    /// its calls with [`Self::reveal_length`]'s.
    #[must_use]
    pub fn lowest(self, x: Length) -> Length {
        x - self.0
    }

    /// The high end of the range a value measured as `x` to this accuracy may stand for
    /// (`x + bound`). It is an end of that value's possible range, to compare with the
    /// end of another range, not a number to branch on alone. `cargo xtask lint` counts
    /// its calls with [`Self::reveal_length`]'s.
    #[must_use]
    pub fn highest(self, x: Length) -> Length {
        x + self.0
    }
}

impl Accuracy {
    /// The bound of two errors that add, `None` where the sum is past the largest finite
    /// bound (where `+` would give that largest bound).
    #[must_use]
    pub fn checked_add(self, other: Self) -> Option<Self> {
        Self::new(self.0 + other.0)
    }
}

/// The bound of two errors that add.
impl Add for Accuracy {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::kept(self.0.0 + rhs.0.0)
    }
}

/// The bound padded by `pad` (at least 0): a rounding or a margin on top of it.
impl Add<Length> for Accuracy {
    type Output = Self;
    fn add(self, pad: Length) -> Self {
        Self::kept(self.0.0 + pad.0)
    }
}

impl Resolution {
    /// The default resolution, [`crate::consts::ZONE_DEFAULT`] (solidcore's system zone
    /// tolerance).
    pub const DEFAULT: Self = Self(Length(crate::consts::ZONE_DEFAULT));

    /// The resolution `r`, if it is one: finite and above 0.
    #[must_use]
    pub fn new(r: Length) -> Option<Self> {
        (r.mm().is_finite() && r.mm() > 0.0).then_some(Self(r))
    }

    /// The zone tolerance: the resolution itself, the distance within which two places
    /// are one (solidcore's `zone_tol3d`).
    #[must_use]
    pub const fn zone(self) -> Length {
        self.0
    }

    /// The section tolerance, twice the zone (solidcore's `xsect_tol3d`): how far a
    /// computed intersection may stand from each of the entities it lies on.
    #[must_use]
    pub fn xsect(self) -> Length {
        self.0 * 2.0
    }

    /// The approximation tolerance, half the zone (solidcore's `approx_tol3d`): how far a
    /// fitted entity may stand from the one it approximates.
    #[must_use]
    pub fn approx(self) -> Length {
        self.0 * 0.5
    }
}

impl Default for Resolution {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// The distance within which two places, on entities of accuracies `a` and `b`, are one
/// place for an operation of resolution `res`: the largest of the three
/// (`docs/09-tolerances.md` §3.1, solidcore's `coincidence_tol_3d`). The one arithmetic
/// between the two kinds of tolerance.
#[must_use]
pub fn coincident(res: Resolution, a: Accuracy, b: Accuracy) -> Length {
    res.0.max(a.0).max(b.0)
}

impl ParamTol {
    /// A tolerance of `value` parameter units.
    #[must_use]
    pub const fn new(value: f64) -> Self {
        Self(value)
    }

    /// The tolerance in parameter units.
    #[must_use]
    pub const fn value(self) -> f64 {
        self.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_pass_through_unchanged() {
        let x = 1.0e-5;
        let a = Accuracy::new(Length::from_mm(x)).map(|a| a.reveal_length().mm());
        let r = Resolution::new(Length::from_mm(x)).map(|r| r.zone().mm());
        assert_eq!(a.map(f64::to_bits), Some(x.to_bits()));
        assert_eq!(r.map(f64::to_bits), Some(x.to_bits()));
        assert_eq!(Length::from_mm(x).mm().to_bits(), x.to_bits());
        assert_eq!(ParamTol::new(x).value().to_bits(), x.to_bits());
    }

    #[test]
    fn only_checked_values_are_tolerances() {
        for bad in [0.0, -1.0e-5, f64::NAN, f64::INFINITY] {
            assert_eq!(Resolution::new(Length::from_mm(bad)), None, "{bad}");
        }
        for bad in [-1.0e-5, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(Accuracy::new(Length::from_mm(bad)), None, "{bad}");
        }
        let neg_zero = Accuracy::new(Length::from_mm(-0.0));
        assert_eq!(neg_zero.map(|a| a.reveal_length().mm().to_bits()), Some(0));
        assert_eq!(Resolution::DEFAULT.zone().mm(), crate::consts::ZONE_DEFAULT);
    }

    #[test]
    fn coincident_is_the_largest() {
        let res = Resolution::DEFAULT;
        let small = Accuracy::ZERO;
        let big = Accuracy::new(Length::from_mm(4.0e-5)).unwrap_or(Accuracy::ZERO);
        assert_eq!(coincident(res, small, small), res.zone());
        assert_eq!(coincident(res, big, small), big.reveal_length());
        assert_eq!(coincident(res, small, big), big.reveal_length());
    }

    fn acc(mm: f64) -> Accuracy {
        Accuracy::new(Length::from_mm(mm)).unwrap_or(Accuracy::ZERO)
    }

    fn bits(a: Accuracy) -> u64 {
        a.reveal_length().mm().to_bits()
    }

    #[test]
    fn combining_keeps_the_arithmetic_and_the_bound() {
        let (a, b) = (acc(1.0e-5), acc(3.0e-7));
        assert_eq!(bits(a.max(b)), 1.0e-5_f64.to_bits());
        assert_eq!(bits(b.max(a)), 1.0e-5_f64.to_bits());
        assert_eq!(bits(a + b), (1.0e-5 + 3.0e-7_f64).to_bits());
        assert_eq!(
            bits(a + Length::from_mm(2.0e-9)),
            (1.0e-5 + 2.0e-9_f64).to_bits()
        );
        assert_eq!(bits(a.scaled(2.0)), (1.0e-5 * 2.0_f64).to_bits());
        assert_eq!(
            bits(Accuracy::of_zone(Length::from_mm(1.0e-6))),
            1.0e-6_f64.to_bits()
        );
        assert_eq!(
            a.angle_at(Length::from_mm(10.0)).to_bits(),
            (1.0e-5 / 10.0_f64).to_bits()
        );
        // Past what a bound can hold: none is known (the largest), or exact.
        let big = acc(f64::MAX);
        assert_eq!(bits(big + big), f64::MAX.to_bits());
        assert_eq!(big.checked_add(big), None);
        assert_eq!(
            a.checked_add(b).map(bits),
            Some((1.0e-5 + 3.0e-7_f64).to_bits())
        );
        assert_eq!(bits(a.scaled(f64::NAN)), f64::MAX.to_bits());
        assert_eq!(bits(a.scaled(-1.0)), 0);
        assert_eq!(bits(a + Length::from_mm(-1.0)), 0);
        assert_eq!(
            bits(Accuracy::of_zone(Length::from_mm(f64::INFINITY))),
            f64::MAX.to_bits()
        );
        assert_eq!(bits(Accuracy::of_zone(Length::from_mm(-0.0))), 0);
    }

    #[test]
    fn decisions_read_the_bound_as_comparisons_do() {
        let a = acc(1.0e-5);
        let at = Length::from_mm;
        assert!(a.covers(at(1.0e-5)) && a.covers(at(0.0)) && !a.covers(at(2.0e-5)));
        assert!(a.exceeds(at(0.0)) && !a.exceeds(at(1.0e-5)));
        assert!(a.short_of(at(2.0e-5)) && !a.short_of(at(1.0e-5)));
        assert!(a.settled(at(1.0e-5)) && !a.settled(at(1.1e-5)));
        assert!(acc(1.0e-6).finer_than(a) && !a.finer_than(a));
        // A NaN distance is neither within the bound nor past it, as `<=` and `>` read it.
        let nan = at(f64::NAN);
        assert!(!a.covers(nan) && !a.exceeds(nan) && !a.short_of(nan) && !a.settled(nan));
        assert_eq!(
            a.lowest(at(3.0)).mm().to_bits(),
            (3.0 - 1.0e-5_f64).to_bits()
        );
        assert_eq!(
            a.highest(at(3.0)).mm().to_bits(),
            (3.0 + 1.0e-5_f64).to_bits()
        );
    }
}
