// Moved from solidcore `solidcore/crates/solidcore/src/geom/extent1d.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: `source/SMLib/src/SmExtent1d.cpp`,
// `source/SMLib/inc/SmExtent1d.h`, `source/SMLib/src/SmExtentNd.cpp`,
// `source/SMLib/inc/SmExtentNd.h`.
// Changes: the digest impl `Content::content` stays in solidcore; errors are `NumError`; the
// test `set_operations` checks the error variant in place of the status number; paths.
// `is_defined` (`AssertDefined`, the destructor's `SM_UNDEF_DOUBLE` sentinel) is gone
// (`docs/01-architecture.md` §10.1); the test `construct_and_access` drops its two checks.
// Then the inside-out empty interval (`min = 1e20`, `max = -1e20`) went: an `Extent1d` is never
// inverted, and a fold is a `Hull1d` (±inf until a value is added, `finish` gives `None` when
// none was). `new`, `Default`, `init`, `is_init`, `has_negative_length`, `from_raw`, the
// `set_*` setters, `add_value` and `ExtentPointType::code` went; `from_bounds`, `with_min`,
// `with_max`, `shrunk` and `intersect` answer `Option`; the swapping constructor is `spanning`;
// the transforms take and return the value; `dont_cross: bool` is `AtSeam`; `ExtentNd` is built
// from its intervals.
// Then the ends became finite by construction (research 63 P0, D1): `from_bounds` is `new`, and
// it, `point`, `spanning` and the transforms refuse a non-finite end (`Option`); `UNBOUNDED`,
// `boundary_type`, `is_bounded` and `approximate_unbounded*` went (a missing end is a
// `ParamDomain` variant); `ClampVector` clamps every interval.
//! One-dimensional intervals (`[min, max]`, often a curve's parameter domain) with
//! clamping, snapping, normalised evaluation/inversion, set operations, predicates,
//! periodic wrapping/containment/intersection, and N-dimensional interval boxes.
//!
//! Upstream: `source/SMLib/src/SmExtent1d.cpp`, `source/SMLib/inc/SmExtent1d.h`,
//! `source/SMLib/src/SmExtentNd.cpp`, `source/SMLib/inc/SmExtentNd.h`.
//!
//! | Rust                                         | Upstream                                     |
//! |----------------------------------------------|----------------------------------------------|
//! | [`Extent1d`]                                 | `SmExtent1d`                                 |
//! | [`Hull1d`] ([`Hull1d::EMPTY`], [`Hull1d::add`], [`Hull1d::finish`]) | `SmExtent1d()`, `Init`, `AddValue`, `IsInit` |
//! | [`Extent1d::point`]                          | `SmExtent1d(double)`                         |
//! | [`Extent1d::spanning`]                       | `SmExtent1d(double, double)`                 |
//! | [`Extent1d::new`]                            | `SetMinMax` (`None` where it fails)          |
//! | [`Extent1d::with_min`], [`Extent1d::with_max`] | `SetMin`, `SetMax` (`None` where they fail) |
//! | `Clone`/`Copy`                               | copy constructor, `operator=`, destructor    |
//! | [`Extent1d::negated`]                        | `Negate`                                     |
//! | [`Extent1d::translated`]                     | `Translate`                                  |
//! | [`Extent1d::min`], [`Extent1d::max`], [`Extent1d::mid`] | `GetMin`, `GetMax`, `GetMid`      |
//! | [`Extent1d::length`]                         | `GetLength`                                  |
//! | [`Extent1d::max_dimension`]                  | `GetMaxDimension`                            |
//! | [`Extent1d::t_left_eval`]                    | `GetTLeftEval`                               |
//! | [`Extent1d::clamp_value`]                    | `ClampValue`                                 |
//! | [`Extent1d::snap_value`]                     | `SnapValue`                                  |
//! | [`Extent1d::evaluate`]                       | `Evaluate`                                   |
//! | [`Extent1d::union`]                          | `Union`                                      |
//! | [`Extent1d::distance_from`]                  | `DistanceFrom`                               |
//! | [`Extent1d::intersect`]                      | `Intersect` (`None` where it fails)          |
//! | [`Extent1d::expanded`], [`Extent1d::shrunk`] | `ExpandAbsolute`                             |
//! | [`Extent1d::expanded_relative`]              | `ExpandRelative`                             |
//! | [`Extent1d::scaled`]                         | `Scale`                                      |
//! | [`Extent1d::inversion`], [`Inversion`]       | `Inversion`                                  |
//! | [`Extent1d::are_disjoint`]                   | `AreDisjoint`                                |
//! | [`Extent1d::are_equal`]                      | `AreEqual(const SmExtent1d&, double)`        |
//! | [`Extent1d::are_equal_bounds`]               | `AreEqual(double, double, double)`           |
//! | [`Extent1d::is_contained_by`]                | `IsContainedBy`                              |
//! | [`Extent1d::contains_value`]                 | `ContainsValue`                              |
//! | [`Extent1d::is_value_on_boundary`]           | `IsValueOnBoundary`                          |
//! | [`Extent1d::classify_point`], [`ExtentPointType`] | `ClassifyPoint`, `SmExtentPointType`    |
//! | [`Extent1d::is_degenerate`]                  | `IsDegenerate`                               |
//! | [`Extent1d::are_same`]                       | `operator==`                                 |
//! | [`Extent1d::are_disjoint_periodic`]          | `AreDisjointPeriodic`                        |
//! | [`Extent1d::periodic_wrap`]                  | `PeriodicWrap`                               |
//! | [`Extent1d::intersect_periodic`], [`AtSeam`] | `IntersectPeriodic`                          |
//! | [`Extent1d::clamp_periodic_value`]           | `ClampPeriodicValue`                         |
//! | [`Extent1d::contains_periodic_value`], [`PeriodicContainment`] | `ContainsPeriodicValue`    |
//! | [`Extent1d::is_closed`]                      | `IsClosed`                                   |
//! | [`Extent1d::is_value_on_periodic_boundary`]  | `IsValueOnPeriodicBoundary`                  |
//! | [`ExtentNd`], [`ExtentNd::new`]              | `SmExtentNd`, `SmExtentNd(ULONG)` and the assignments, destructor |
//! | [`ExtentNd::get`], [`ExtentNd::get_mut`]     | `operator[] const`, `operator[]`             |
//! | [`ExtentNd::clamp_vector`]                   | `ClampVector`                                |
//! | `are_same`, `are_same_to_tol` (private)      | `SM_ARE_SAME`, `SM_ARE_SAME_TO_TOL`          |
//!
//! Deviations:
//! - Out-params become return values: [`Inversion`], [`PeriodicContainment`], tuples.
//!   Optional out-params are always computed (they have no side effects).
//! - Both ends are finite (research 63 D1). Upstream marks a missing end with
//!   `±SM_INFINITE_PARAMETER` (1234567) and skips it in `Translate`, `Scale`,
//!   `ExpandAbsolute`, `ExpandRelative` and `ClampVector`; here a missing end is a
//!   [`ParamDomain`](crate::domain::ParamDomain) variant, never an interval end, and numeric work
//!   runs on its finite working extent. So `SetUnbounded`, `IsBounded` and
//!   `ApproximateUnbounded` have no counterpart on the interval. A constructor or transform
//!   whose end would be ±inf or NaN answers `None` where upstream stores it.
//! - Status codes: `SM_ERR_INVALID_INPUT` is [`NumError::InvalidInput`]; `SM_ERR`
//!   is a typed [`crate::error::NumFailure`] (status 1001). The non-periodic branch of
//!   `IntersectPeriodic` leaves an `Init()` interval as the result when it fails; the Rust
//!   error carries no result. `Intersect`'s failure is `None`.
//! - No interval is inverted, so the pin's `Init()` state is a [`Hull1d`] with nothing added.
//!   A hull starts at ±inf, not ±1e20: values beyond ±1e20 keep their place in it.
//! - `ClampVector` keeps upstream's in/out arrays (`SetSize` keeps the existing
//!   prefix and zero-fills, counts are incremented); arrays shorter than the dimension (undefined behaviour upstream)
//!   are rejected with [`NumError::InvalidInput`].
//! - `ContainsPeriodicValue` moves a value within the tolerance of the top of the period
//!   above the start down by the period, and keeps it where that lies in the interval,
//!   instead of setting it to the start (WR-509, #1518; tangency-labs/smlib#46).
//! - `Inversion` of a zero-length interval at its own point has no parameter (`None`):
//!   upstream's `denom < |numer| * SM_EFF_ZERO` test let `0/0` through as NaN.
//! - `SM_ASSERT*` debug checks and the error-log side effect of `SE(...)` are not
//!   ported (they do not change results). The destructor's "undefined" sentinel has
//!   no Rust counterpart (a dropped value cannot be used), nor has `AssertDefined`.

use crate::eft::{fma, two_prod, two_sum};
use crate::error::{Invalid, Limit, NumError, Result};
use crate::limits::try_reserve_total;
use crate::math::{EFF_ZERO, EFF_ZERO_DEG};
use crate::tol::{are_same, are_same_to_tol};

/// Classification of a value against an interval (`SmExtentPointType`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ExtentPointType {
    /// `SM_EP_START`: on the minimum boundary.
    Start,
    /// `SM_EP_INSIDE`: in the interior.
    Inside,
    /// `SM_EP_END`: on the maximum boundary.
    End,
    /// `SM_EP_BOTH`: on both boundaries (degenerate interval).
    Both,
    /// `SM_EP_OUTSIDE`: outside the interval.
    Outside,
    /// `SM_EP_UNKNOWN`: not classified.
    Unknown,
}

/// Result of [`Extent1d::inversion`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Inversion {
    /// The normalised parameter, `None` for a (near) zero-length interval (upstream
    /// `SM_UNDEF_DOUBLE`).
    pub parameter: Option<f64>,
    /// True when the value lies in the closed interval.
    pub contained: bool,
}

impl Inversion {
    /// True when upstream returns `SM_SUCCESS` (contained and a parameter exists).
    #[must_use]
    pub const fn is_success(&self) -> bool {
        self.contained && self.parameter.is_some()
    }
}

/// Result of [`Extent1d::contains_periodic_value`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PeriodicContainment {
    /// True when the value, after accounting for periodicity, is inside within the
    /// tolerance.
    pub contained: bool,
    /// Best "contained" periodic value (no snapping).
    pub periodic_value: f64,
    /// Distance from the periodic value to the minimum boundary.
    pub dist_to_min: f64,
    /// Distance from the periodic value to the maximum boundary.
    pub dist_to_max: f64,
}

/// The size, `2^960`, above which [`Extent1d::intersect_periodic`] works on smaller numbers.
const LARGE: f64 = 9.745_314_011_4e288;

/// What [`Extent1d::intersect_periodic`] does at this interval's ends when the other
/// interval runs across them (upstream's `bDontCross`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum AtSeam {
    /// Keep a piece whole across the seam (`bDontCross = false`, upstream's default).
    #[default]
    Join,
    /// Split pieces at this interval's ends (`bDontCross = true`).
    Split,
}

/// A closed interval `[min, max]` on the real line (`SmExtent1d`), never inverted.
///
/// The invariant is `min <= max` with both ends finite: no constructor or transform stores
/// ±inf, NaN or an inverted pair (each answers `None` instead). An interval that may be absent
/// is an `Option<Extent1d>`; a fold over values is a [`Hull1d`]. A parameter with a missing
/// end is a [`ParamDomain`](crate::domain::ParamDomain), not an interval.
///
/// `PartialEq` compares the ends exactly (not upstream `operator==`, which is
/// [`Extent1d::are_same`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Extent1d {
    min: f64,
    max: f64,
}

/// A running hull of values, for folds (`SmExtent1d()` then `AddValue`).
///
/// It starts at the identity of the union, `[+inf, -inf]`, so [`Hull1d::add`] needs no
/// branch; [`Hull1d::finish`] is `None` until a value other than NaN was added, and `None`
/// once ±inf was. A NaN value is passed over (`f64::min` and `f64::max`), as upstream's
/// comparisons pass it. `f64::min(0.0, -0.0)` may give either zero, so the sign of a zero
/// end is open; no result reads it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hull1d {
    min: f64,
    max: f64,
}

impl Default for Hull1d {
    fn default() -> Self {
        Self::EMPTY
    }
}

impl Hull1d {
    /// Nothing added.
    pub const EMPTY: Self = Self {
        min: f64::INFINITY,
        max: f64::NEG_INFINITY,
    };

    /// Grows the hull to cover `v` (`AddValue`).
    #[inline]
    pub fn add(&mut self, v: f64) {
        self.min = self.min.min(v);
        self.max = self.max.max(v);
    }

    /// Grows the hull to cover the interval `e`.
    #[inline]
    pub fn add_extent(&mut self, e: Extent1d) {
        self.min = self.min.min(e.min);
        self.max = self.max.max(e.max);
    }

    /// The hull of both.
    #[must_use]
    pub fn union(self, other: Self) -> Self {
        Self {
            min: self.min.min(other.min),
            max: self.max.max(other.max),
        }
    }

    /// The interval covered, `None` when nothing was added or ±inf was.
    #[must_use]
    pub fn finish(self) -> Option<Extent1d> {
        Extent1d::new(self.min, self.max)
    }
}

impl FromIterator<f64> for Hull1d {
    fn from_iter<I: IntoIterator<Item = f64>>(values: I) -> Self {
        let mut h = Self::EMPTY;
        for v in values {
            h.add(v);
        }
        h
    }
}

impl Extent1d {
    /// The interval `[min, max]`, `None` when an end is not finite or `min > max`
    /// (`SetMinMax`, which refuses the inverted pair).
    #[must_use]
    #[inline]
    pub fn new(min: f64, max: f64) -> Option<Self> {
        (min.is_finite() && max.is_finite() && min <= max).then_some(Self { min, max })
    }

    /// The degenerate interval `[v, v]`, `None` when `v` is not finite
    /// (`SmExtent1d(double)`).
    #[must_use]
    pub const fn point(v: f64) -> Option<Self> {
        if v.is_finite() {
            Some(Self { min: v, max: v })
        } else {
            None
        }
    }

    /// The interval spanned by `a` and `b`, swapped when `a > b`, `None` when either is not
    /// finite (`SmExtent1d(double, double)`).
    #[must_use]
    #[inline]
    pub fn spanning(a: f64, b: f64) -> Option<Self> {
        let (min, max) = if a > b { (b, a) } else { (a, b) };
        // `&`, not `&&`: both checks run, so the test compiles without a branch.
        (a.is_finite() & b.is_finite()).then_some(Self { min, max })
    }

    /// `[min, max]` for ends the caller holds ordered and finite: a box's interval, whose
    /// invariant is this one's.
    pub(crate) const fn from_ordered(min: f64, max: f64) -> Self {
        Self { min, max }
    }

    /// The smallest interval covering `values`, `None` for none (a [`Hull1d`] fold).
    #[must_use]
    pub fn hull<I: IntoIterator<Item = f64>>(values: I) -> Option<Self> {
        values.into_iter().collect::<Hull1d>().finish()
    }

    /// This interval with its lower end `min`, `None` when that is above the upper end or
    /// not finite (`SetMin`).
    #[must_use]
    pub fn with_min(self, min: f64) -> Option<Self> {
        Self::new(min, self.max)
    }

    /// This interval with its upper end `max`, `None` when that is below the lower end or
    /// not finite (`SetMax`).
    #[must_use]
    pub fn with_max(self, max: f64) -> Option<Self> {
        Self::new(self.min, max)
    }

    /// Mirrored about zero: `[-max, -min]` (`Negate`).
    #[must_use]
    pub fn negated(self) -> Self {
        Self {
            min: -self.max,
            max: -self.min,
        }
    }

    /// Both ends shifted by `v`, `None` when an end would not be finite (`Translate`).
    #[must_use]
    #[inline]
    pub fn translated(self, v: f64) -> Option<Self> {
        Self::new(self.min + v, self.max + v)
    }

    /// Lower end (`GetMin`).
    #[must_use]
    pub const fn min(&self) -> f64 {
        self.min
    }

    /// Upper end (`GetMax`).
    #[must_use]
    pub const fn max(&self) -> f64 {
        self.max
    }

    /// Centre, `(max + min) / 2` (`GetMid`).
    #[must_use]
    pub fn mid(&self) -> f64 {
        (self.max + self.min) / 2.0
    }

    /// `max - min` (`GetLength`).
    #[must_use]
    pub fn length(&self) -> f64 {
        self.max - self.min
    }

    /// The larger absolute end value (`GetMaxDimension`).
    #[must_use]
    pub fn max_dimension(&self) -> f64 {
        self.max.abs().max(self.min.abs())
    }

    /// True when `t` is in the lower half of the interval (`t <= mid`): evaluate
    /// "from the left" at a boundary between intervals (`GetTLeftEval`).
    #[must_use]
    pub fn t_left_eval(&self, t: f64) -> bool {
        let mid = (self.min + self.max) / 2.0;
        t <= mid
    }

    /// `v` clamped to the interval (`ClampValue`).
    #[must_use]
    pub fn clamp_value(&self, v: f64) -> f64 {
        if v < self.min {
            self.min
        } else if v > self.max {
            self.max
        } else {
            v
        }
    }

    /// `v` clamped to the interval, snapping values within `tol` of an end to that
    /// end (`SnapValue`; upstream default `tol` is `EFF_ZERO`).
    #[must_use]
    pub fn snap_value(&self, v: f64, tol: f64) -> f64 {
        if v < self.min + tol {
            self.min
        } else if v > self.max - tol {
            self.max
        } else {
            v
        }
    }

    /// The value at normalised parameter `t`: `0` gives `min`, `1` gives `max`
    /// (exactly), other values interpolate or extrapolate (`Evaluate`).
    #[must_use]
    pub fn evaluate(&self, t: f64) -> f64 {
        if t == 0.0 {
            return self.min;
        }
        if t == 1.0 {
            return self.max;
        }
        self.min + t * (self.max - self.min)
    }

    /// The smallest interval containing both (`Union`).
    ///
    /// Each end is `f64::min`/`f64::max` of the two, so `min(0.0, -0.0)` may give either
    /// zero; no result reads the sign of a zero end.
    #[must_use]
    pub fn union(self, other: Self) -> Self {
        Self {
            min: self.min.min(other.min),
            max: self.max.max(other.max),
        }
    }

    /// Distance from `v` to the interval, `0` inside (`DistanceFrom`).
    #[must_use]
    pub fn distance_from(&self, v: f64) -> f64 {
        if v < self.min {
            return self.min - v;
        }
        if v > self.max {
            return v - self.max;
        }
        0.0
    }

    /// The overlap of two intervals, `None` when they are disjoint (`Intersect`, which
    /// then fails and sets the result to `Init()`).
    #[must_use]
    pub fn intersect(self, other: Self) -> Option<Self> {
        if self.are_disjoint(&other, 0.0) {
            return None;
        }
        Some(Self {
            min: self.min.max(other.min),
            max: self.max.min(other.max),
        })
    }

    /// Both ends moved by `d`, outwards when `d > 0` and inwards when `d < 0`
    /// (`ExpandAbsolute`), `None` when that inverts the interval or an end is not finite.
    #[inline]
    fn moved_out(self, d: f64) -> Option<Self> {
        Self::new(self.min - d, self.max + d)
    }

    /// Both ends moved outwards by `d` (`ExpandAbsolute` with `d >= 0`), `None` when an
    /// end would not be finite. A `d` below zero or NaN leaves the interval as it is:
    /// shrinking is [`Extent1d::shrunk`].
    #[must_use]
    #[inline]
    pub fn expanded(self, d: f64) -> Option<Self> {
        if d > 0.0 {
            self.moved_out(d)
        } else {
            Some(self)
        }
    }

    /// Both ends moved inwards by `d` (`ExpandAbsolute(-d)`), `None` when that inverts the
    /// interval or an end is not finite.
    #[must_use]
    pub fn shrunk(self, d: f64) -> Option<Self> {
        self.moved_out(-d)
    }

    /// Both ends moved outwards by `factor * length` (`ExpandRelative` with
    /// `factor >= 0`), `None` when an end would not be finite. A `factor` below zero or NaN
    /// leaves the interval as it is.
    #[must_use]
    pub fn expanded_relative(self, factor: f64) -> Option<Self> {
        if factor > 0.0 {
            self.moved_out((self.max - self.min) * factor)
        } else {
            Some(self)
        }
    }

    /// Both ends multiplied by `s` (any sign), re-ordered if needed, `None` when an end
    /// would not be finite (`Scale`).
    #[must_use]
    #[inline]
    pub fn scaled(self, s: f64) -> Option<Self> {
        Self::spanning(self.min * s, self.max * s)
    }

    /// The normalised parameter of `v` (inverse of [`Extent1d::evaluate`], not
    /// clamped) (`Inversion`); `None` for a zero-length interval, at its own point too
    /// (upstream's `<` let `0/0` through there as NaN).
    #[must_use]
    pub fn inversion(&self, v: f64) -> Inversion {
        let contained = self.contains_value(v, 0.0);
        let numer = v - self.min;
        let denom = self.max - self.min;
        let parameter = if denom <= numer.abs() * EFF_ZERO {
            None
        } else {
            Some(numer / denom)
        };
        Inversion {
            parameter,
            contained,
        }
    }

    /// True when the intervals are separated by more than `-tol` (touching intervals
    /// are not disjoint for `tol = 0`) (`AreDisjoint`). So a `tol` above 0 also calls intervals
    /// disjoint that overlap by less than it. The boxes take `tol` with the other sign:
    /// [`Extent2d::are_disjoint`](crate::extent2d::Extent2d::are_disjoint) and
    /// [`Extent3d::are_disjoint`](crate::extent3d::Extent3d::are_disjoint) ask for a gap of
    /// more than `tol`.
    #[must_use]
    pub fn are_disjoint(&self, other: &Self, tol: f64) -> bool {
        (self.min > other.max - tol) || (self.max < other.min + tol)
    }

    /// True when both ends agree to within `|tol|` (`AreEqual(const SmExtent1d&)`).
    #[must_use]
    pub fn are_equal(&self, other: &Self, tol: f64) -> bool {
        self.are_equal_bounds(other.min, other.max, tol)
    }

    /// True when the ends agree with `min`, `max` to within `|tol|`
    /// (`AreEqual(double, double, double)`).
    #[must_use]
    pub fn are_equal_bounds(&self, min: f64, max: f64, tol: f64) -> bool {
        are_same_to_tol(self.min, min, tol) && are_same_to_tol(self.max, max, tol)
    }

    /// True when `self` lies inside `other` grown by `tol` (`IsContainedBy`).
    #[must_use]
    pub fn is_contained_by(&self, other: &Self, tol: f64) -> bool {
        other.min - tol <= self.min && other.max + tol >= self.max
    }

    /// True when `min - tol <= v <= max + tol` (`ContainsValue`).
    #[must_use]
    pub fn contains_value(&self, v: f64, tol: f64) -> bool {
        v >= self.min - tol && v <= self.max + tol
    }

    /// Whether `v` is within `tol` (strictly) of an end, and the *other* end
    /// (`IsValueOnBoundary`; upstream default `tol` is `EFF_ZERO`; the second value is
    /// its optional out-param, meaningful only when the first is true).
    #[must_use]
    pub fn is_value_on_boundary(&self, v: f64, tol: f64) -> (bool, f64) {
        let del_min = (v - self.min).abs();
        let del_max = (v - self.max).abs();
        let on_min = del_min < tol;
        let on_max = del_max < tol;
        let other = if on_min && on_max {
            if del_min < del_max {
                self.max
            } else {
                self.min
            }
        } else if on_min {
            self.max
        } else {
            self.min
        };
        (on_min || on_max, other)
    }

    /// Classifies `v` as on an end, inside or outside (`ClassifyPoint`; upstream
    /// default `tol` is `EFF_ZERO`).
    #[must_use]
    pub fn classify_point(&self, v: f64, tol: f64) -> ExtentPointType {
        if (v - self.min).abs() <= tol && (v - self.max).abs() <= tol {
            ExtentPointType::Both
        } else if (v - self.min).abs() <= tol {
            ExtentPointType::Start
        } else if (v - self.max).abs() <= tol {
            ExtentPointType::End
        } else if v - self.min >= 0.0 && self.max - v >= 0.0 {
            ExtentPointType::Inside
        } else {
            ExtentPointType::Outside
        }
    }

    /// True when the length is within `tol` of zero (`IsDegenerate`).
    #[must_use]
    pub fn is_degenerate(&self, tol: f64) -> bool {
        (self.min >= self.max - tol) && (self.min <= self.max + tol)
    }

    /// Both ends equal up to the scaled zero (`operator==`).
    #[must_use]
    pub fn are_same(&self, other: &Self) -> bool {
        are_same(self.min, other.min) && are_same(self.max, other.max)
    }

    /// True when, in a periodic space of length `period`, neither interval contains
    /// an end of the other (`AreDisjointPeriodic`; upstream default `tol` is `-1`,
    /// meaning `EFF_ZERO_DEG`).
    #[must_use]
    pub fn are_disjoint_periodic(&self, other: &Self, period: f64, tol: f64) -> bool {
        !self
            .contains_periodic_value(other.min, period, tol)
            .contained
            && !self
                .contains_periodic_value(other.max, period, tol)
                .contained
            && !other
                .contains_periodic_value(self.min, period, tol)
                .contained
            && !other
                .contains_periodic_value(self.max, period, tol)
                .contained
    }

    /// `v` wrapped into the interval, treating its length as the period; values
    /// within `EFF_ZERO` of an end snap to it. Returns `v` for a (near) zero-length
    /// interval or when `v` is too large to wrap (`PeriodicWrap`): one period does not change it.
    ///
    /// A `v` outside of the interval gives a NaN when the length of the interval overflows. It
    /// gives an infinity when the length of the periods between `v` and the interval overflows.
    #[must_use]
    pub fn periodic_wrap(&self, v: f64) -> f64 {
        wrap(self.min, self.max, self.length(), v)
    }

    /// The intersection of two intervals of the same periodic space of length
    /// `period` (`0`: not periodic, as [`Extent1d::intersect`]): 0, 1 or 2 intervals,
    /// contiguous where possible, or one for each copy of `other` in an interval longer than the
    /// period. With [`AtSeam::Split`], results are split at this
    /// interval's boundaries (`IntersectPeriodic`; upstream default [`AtSeam::Join`]). The sign
    /// of `period` has no meaning.
    ///
    /// The pieces of an interval longer than the period are in order and apart, however many. All
    /// of the interval is the answer where `other` covers the circle. An interval whose start is so
    /// large that the period is about its zero, and one with an end or a period above `2^960`, is
    /// split at its boundaries in both modes.
    ///
    /// No budget pays for the pieces, about `self.length() / period` of them and up to the number
    /// [`crate::limits::MAX_ALLOC_BYTES`] holds: a caller whose period or interval comes from outside
    /// asks that quotient first, and charges it or refuses.
    ///
    /// Fails (`SM_ERR`) for `period == 0` and disjoint intervals (upstream's
    /// result is then one `Init()` interval), with `InvalidInput` for a period that is
    /// not finite or that carries a piece's end past the finite range, and with `Exhausted` for more
    /// pieces than [`crate::limits::MAX_ALLOC_BYTES`] holds.
    pub fn intersect_periodic(
        &self,
        other: &Self,
        period: f64,
        at_seam: AtSeam,
    ) -> Result<Vec<Self>> {
        let dont_cross = at_seam == AtSeam::Split;
        let mut out = Vec::new();
        if !period.is_finite() {
            return Err(NumError::InvalidInput {
                operation: "geom::extent1d::Extent1d::intersect_periodic",
                reason: Invalid::NotFinite,
            });
        }
        if period == 0.0 {
            out.push(self.intersect(*other).ok_or_else(|| {
                NumError::failed(
                    "geom::extent1d::Extent1d::intersect_periodic",
                    crate::error::NumFailure::Disjoint {
                        a: [self.min, self.max],
                        b: [other.min, other.max],
                    },
                )
            })?);
            return Ok(out);
        }

        let turn = period.abs();
        // A turn or more, by the exact length between its ends, holds a copy of every value: the
        // places of its ends do not say so. So does a turn as it is stored: one end is the other a
        // turn on, rounded, and what the rounding took is little beside a turn. The size of the ends
        // alone tells nothing: one just short of a turn leaves a gap. One turn told as closed is
        // split at its seam below.
        let (length, rest) = two_sum(other.max, -other.min);
        let stored = (other.min + turn == other.max || other.max - turn == other.min)
            && turn - length <= 1e-6 * turn;
        let whole = length > turn || length == turn && rest >= 0.0 || stored;
        // (at a period of about the zero, a point is told as closed too: below, all of `self` is
        // the answer, cut at the point's place where it is split)
        let tiny = turn <= EFF_ZERO;
        let closed = other.is_closed(turn) && (tiny || other.length() > 0.5 * turn);
        // (a length that overflows is told as closed at every period)
        let longer =
            !tiny && self.length() > turn && !(self.is_closed(turn) && self.length().is_finite());
        if whole && !other.is_closed(turn) || closed && longer {
            out.push(*self);
            return Ok(out);
        }
        // Beside a start this large the zeros below are as long as the period.
        let small = turn <= 16.0 * EFF_ZERO * (1.0 + self.min.abs());
        // (places overflow, and beside a period this long the ends are lost)
        let size = self.largest();
        let large = size.max(turn) > LARGE || turn > 4096.0 * (1.0 + size);
        if longer || !tiny && (small || large) {
            return self.copies_met_at_any_size(other, turn);
        }

        let (lo, hi) = (self.min, self.min + turn);
        let this_min = self.min;
        let this_max = self.max;
        // (`wrap` leaves a value that a turn does not change; its remainder is exact)
        let place = |v: f64| {
            if !tiny && (v + turn == v || v + (hi - lo) == v) {
                residue(lo, hi, turn, v)
            } else {
                wrap(lo, hi, turn, v)
            }
        };
        let mut other_min = place(other.min);
        // (the ends of a whole turn are one place, also where they round apart)
        let mut other_max = if closed { other_min } else { place(other.max) };
        // The places are rounded, and the two ends of the period are one place: a short piece can
        // seem to go around the seam or to be a turn long, and one of nearly a turn, whose copies
        // leave no gap, can seem short. The length tells them.
        let reach = if closed { 0.0 } else { other.length() };
        let (apart, quarter) = (other_max - other_min, 0.25 * turn);
        let short = reach < quarter && (apart < 0.0 && apart > -quarter || apart > 3.0 * quarter);
        let gapless = reach > 3.0 * quarter && (apart.abs() < quarter || apart < -3.0 * quarter);
        if short || gapless && (apart > -EFF_ZERO || apart < -3.0 * quarter) {
            other_max = other_min;
        }
        // a piece of the answer: `None` where a non-finite `period` left an end non-finite
        let piece = |a: f64, b: f64| {
            Self::spanning(a, b).ok_or(NumError::InvalidInput {
                operation: "geom::extent1d::Extent1d::intersect_periodic",
                reason: Invalid::Overflows,
            })
        };

        if other_min < other_max - EFF_ZERO {
            if (this_min <= other_max + EFF_ZERO) && (this_max >= other_min - EFF_ZERO) {
                let min = this_min.max(other_min);
                let mut max = this_max.min(other_max);
                if are_same(min, max) {
                    max = min;
                }
                out.push(piece(min, max)?);
            }
            if !self.is_closed(turn) && !other.is_closed(turn) && are_same(other_max, hi) {
                out.push(piece(this_min, this_min)?);
            }
        } else if other_min > other_max + EFF_ZERO || gapless {
            let this_closed = self.is_closed(turn);
            if this_closed && !dont_cross {
                out.push(*other);
            } else {
                if this_min <= other_max + EFF_ZERO {
                    if this_min > other_max {
                        other_max = this_min;
                    }
                    if !(this_closed && are_same(this_min, other_max)) {
                        out.push(piece(this_min, this_max.min(other_max))?);
                    }
                }
                if this_max >= other_min - EFF_ZERO {
                    if this_max < other_min {
                        other_min = this_max;
                    }
                    if !(this_closed && are_same(this_max, other_min)) {
                        out.push(piece(this_min.max(other_min), this_max)?);
                    }
                }
            }
        } else if other.is_closed(turn) {
            if dont_cross {
                if self.contains_value(other_min, -EFF_ZERO) {
                    out.push(piece(this_min, other_max)?);
                    out.push(piece(other_min, this_max)?);
                } else {
                    out.push(*self);
                }
            } else {
                out.push(*self);
            }
        } else if other_min <= this_max {
            out.push(piece(other_min, other_min)?);
        } else if other_min >= hi - EFF_ZERO {
            // a turn past the start is the start
            out.push(piece(this_min, this_min)?);
        }
        Ok(out)
    }

    /// The greater size of the two ends.
    fn largest(&self) -> f64 {
        self.min.abs().max(self.max.abs())
    }

    /// [`Self::copies_met`], for all finite ends: ends or a period above [`LARGE`] are first taken
    /// `2^50` times smaller, where no sum of them overflows.
    // perf: rare, and kept out of the callers, whose ordinary path is slower with it inside
    #[cold]
    #[inline(never)]
    fn copies_met_at_any_size(&self, other: &Self, turn: f64) -> Result<Vec<Self>> {
        const UP: f64 = 1_125_899_906_842_624.0;
        const DOWN: f64 = 1.0 / UP;
        if self.largest().max(other.largest()).max(turn) <= LARGE {
            return self.copies_met(other, turn, EFF_ZERO);
        }
        let down = |e: &Self| Self::from_ordered(e.min * DOWN, e.max * DOWN);
        let mut met = down(self).copies_met(&down(other), turn * DOWN, EFF_ZERO * DOWN)?;
        for part in &mut met {
            // (the last bits of an end near zero are lost on the way)
            let up = |v: f64| (v * UP).max(self.min).min(self.max);
            *part = Self::from_ordered(up(part.min), up(part.max));
        }
        Ok(met)
    }

    /// The parts of this interval in the copies of `other` a whole number of periods `turn` away,
    /// in order and apart: a copy that starts where the one before it ends, as both are rounded,
    /// goes on with its piece. For an interval longer than `turn`, or whose start is so large
    /// that `turn` is about its zero, or a `turn` very long beside its ends. No sum of the ends and
    /// `turn` overflows. Ends as near as `zero` meet.
    ///
    /// The remainders of both starts are exact, so each copy is told by its distance from this
    /// start, held in two numbers.
    fn copies_met(&self, other: &Self, turn: f64, zero: f64) -> Result<Vec<Self>> {
        const OPERATION: &str = "geom::extent1d::Extent1d::intersect_periodic";
        let (length, short) = two_sum(self.max, -self.min);
        let (reach, over) = two_sum(other.max, -other.min);
        // how far a copy of `other` starts past this start, less than two turns either way
        let (off, lost) = two_sum(other.min % turn, -(self.min % turn));
        // from two copies before that one, which can reach in, to one that starts past the end,
        // also where the quotient is rounded down
        let count = ((length / turn).ceil() + 5.0) as usize;
        let mut out: Vec<Self> = Vec::new();
        if !try_reserve_total(&mut out, count) {
            return Err(NumError::Exhausted {
                operation: OPERATION,
                limit: Limit::Allocation { count },
            });
        }
        for i in 0..count {
            // how far this copy starts past this start
            let (whole, rest) = two_prod(i as f64 - 2.0, turn);
            let (at, more) = two_sum(off, whole);
            let rest = more + (lost + rest);
            let met =
                (at + reach) + (rest + over) >= -zero && (at - length) + (rest - short) <= zero;
            if !met {
                continue;
            }
            let place = |far: f64, rest: f64| {
                let (v, more) = two_sum(self.min, far);
                (v + (more + rest)).max(self.min).min(self.max)
            };
            let (end, more) = two_sum(at, reach);
            let (from, to) = (place(at, rest), place(end, more + (rest + over)));
            match out.last_mut() {
                Some(last) if from <= last.max => last.max = last.max.max(to),
                _ => out.push(Self::from_ordered(from, to.max(from))),
            }
        }
        Ok(out)
    }

    /// The periodic value of `v` inside the interval, or the nearer end when it is
    /// outside (`ClampPeriodicValue`; upstream default `tol` is `-1`).
    #[must_use]
    pub fn clamp_periodic_value(&self, v: f64, period: f64, tol: f64) -> f64 {
        let c = self.contains_periodic_value(v, period, tol);
        if c.contained {
            c.periodic_value
        } else if c.dist_to_min < c.dist_to_max {
            self.min
        } else {
            self.max
        }
    }

    /// Whether `v`, accounting for a period of length `period` (`0`: not periodic),
    /// lies in the interval to within `tol` (`tol <= 0`: `EFF_ZERO_DEG`), with the
    /// periodic value and its distances to the ends (`ContainsPeriodicValue`). The sign of
    /// `period` has no meaning, but where it is no more than about the zero, is lost in the
    /// start or overflows from it.
    ///
    /// `v` itself is told as [`Extent1d::contains_value`] tells it, by the rounded limits, and a
    /// copy beside a limit by its distance, to that number's last bit: a value past `tol` by less
    /// than such a rounding can be contained.
    #[must_use]
    pub fn contains_periodic_value(&self, v: f64, period: f64, tol: f64) -> PeriodicContainment {
        let zero = if tol > 0.0 { tol } else { EFF_ZERO_DEG };
        let mut contained = self.contains_value(v, zero);
        if contained || period == 0.0 {
            return PeriodicContainment {
                contained,
                periodic_value: v,
                dist_to_min: (v - self.min).abs(),
                dist_to_max: (v - self.max).abs(),
            };
        }

        let turn = period.abs();
        let period = self.turning(period);
        let (lo, hi) = ordered(self.min, self.min + period);
        let mut map = v;
        if !(v >= lo - zero && v <= hi + zero) {
            map = wrap(lo, hi, turn, v);
        }

        // Within some roundings of a limit, or of the start's limits one period up, the rounded
        // place does not tell: the exact distances of `v`'s copies do.
        let sizes = self.min.abs() + self.max.abs() + period.abs() + zero;
        let near = 4.0 * EFF_ZERO + 16.0 * f64::EPSILON * sizes;
        let limits = [self.min - zero, self.max + zero, hi - zero, hi + zero];
        let close = limits.iter().any(|limit| (map - limit).abs() <= near);
        let mut kept_down = false;
        if close {
            if let Some(copy) = self.copy_held(v, turn, map, zero) {
                contained = true;
                kept_down = copy != map;
                map = copy;
            }
        } else {
            contained = map > self.min - zero && map < self.max + zero;
        }

        if !contained && !close && are_same_to_tol(map, hi, zero) {
            // a period down, kept where it lies in the interval; the C++ sets it to the
            // start instead (WR-509, #1518; tangency-labs/smlib#46)
            let down = map - period;
            if down > self.min - zero && down < self.max + zero {
                map = down;
                contained = true;
                kept_down = true;
            }
        }

        let periodic_value =
            if contained && ((v - self.min).abs() < zero || (v - self.max).abs() < zero) {
                v
            } else {
                map
            };
        let mut dist_to_min = map - self.min;
        if kept_down {
            // it can lie up to the tolerance below the start: its distance from it, not a
            // signed offset (assert_valid takes the smaller of the two). Only this new case: other
            // inputs keep the signed value upstream gives them.
            dist_to_min = dist_to_min.abs();
        }
        if dist_to_min > period / 2.0 {
            dist_to_min = period - dist_to_min;
        }
        let mut dist_to_max = (self.max - map).abs();
        if dist_to_max > period / 2.0 {
            dist_to_max = period - dist_to_max;
        }
        PeriodicContainment {
            contained,
            periodic_value,
            dist_to_min,
            dist_to_max,
        }
    }

    /// `period` by its size. One that is no more than the zero, is lost in the start, or overflows from it, turns nothing
    /// and is left as given.
    fn turning(&self, period: f64) -> f64 {
        let turn = period.abs();
        let width = (self.min + turn) - self.min;
        if turn > EFF_ZERO && width > EFF_ZERO && width.is_finite() {
            turn
        } else {
            period
        }
    }

    /// The copy of `v` within `tol` of the interval: `map`'s own, a place of `v` some periods
    /// `turn` away, where that is one, else one beside it or the nearest ones to the start. The
    /// place is in `min - tol..=max + tol`, also where the exact copy rounds past it.
    ///
    /// The remainders of `v` and of the start are exact, however many periods out either lies, and
    /// a copy's distances from the ends are held in the two numbers of each sum and product. Their
    /// last sum rounds: a copy past `tol` by less than its last bit can be held.
    fn copy_held(&self, v: f64, turn: f64, map: f64, tol: f64) -> Option<f64> {
        let (off, lost) = two_sum(v % turn, -(self.min % turn));
        let (length, short) = two_sum(self.max, -self.min);
        // how far the copy `k` lies past the start
        let past = |k: f64| {
            let (whole, rest) = two_prod(k, turn);
            let (at, more) = two_sum(off, whole);
            (at, more + (lost + rest))
        };
        let held = |k: f64| {
            let (at, rest) = past(k);
            // no copy is past a length that overflows
            at + rest >= -tol && (length.is_infinite() || (at - length) + (rest - short) <= tol)
        };
        let own = ((map - self.min - off) / turn).round();
        let first = (-off / turn).ceil();
        let k = [own, own - 1.0, own + 1.0, first, first - 1.0, first + 1.0]
            .into_iter()
            .find(|&k| held(k))?;
        let (low, high) = (self.min - tol, self.max + tol);
        // `wrap` can leave its place a little past the limit it was told by
        if k == own && map >= low && map <= high {
            return Some(map);
        }
        let (at, rest) = past(k);
        let (place, more) = two_sum(self.min, at);
        // not `clamp`: that panics for ends out of order
        Some((place + (more + rest)).max(low).min(high))
    }

    /// True when the interval covers a whole period (`IsClosed`).
    #[must_use]
    pub fn is_closed(&self, period: f64) -> bool {
        period != 0.0 && are_same(self.max - self.min, period)
    }

    /// Whether `v` is within `tol` (strictly) of an end, accounting for periodicity,
    /// and its distance to the nearer end (`IsValueOnPeriodicBoundary`; upstream
    /// default `tol` is `EFF_ZERO`).
    #[must_use]
    pub fn is_value_on_periodic_boundary(&self, v: f64, period: f64, tol: f64) -> (bool, f64) {
        let c = self.contains_periodic_value(v, period, tol);
        let on = c.dist_to_min < tol || c.dist_to_max < tol;
        (on, c.dist_to_min.min(c.dist_to_max))
    }
}

/// [`Extent1d::periodic_wrap`] on the raw ends `[min, max]`: the periodic helpers wrap into
/// `[min, min + period]`, which need not be finite when `period` is not, so they hold no
/// [`Extent1d`]. `turn` is the period itself, which the rounded ends need not be apart by.
fn wrap(min: f64, max: f64, turn: f64, v: f64) -> f64 {
    let period = max - min;
    if period <= EFF_ZERO {
        return v;
    }
    let mut v = v;
    if (v - min).abs() < EFF_ZERO {
        v = min;
    }
    if (v - max).abs() < EFF_ZERO {
        v = max;
    }
    // (a value inside, the ordinary one, has nothing left to do)
    if (min <= v && v <= max) || v + period == v {
        return v;
    }
    let far = v;
    v = turned_in(min, max, period, v);
    // The product of the count and the period rounds, and `period` is not quite `turn`: both
    // grow with the count. Worked out from the value as it was given with one rounding, the
    // place is right to the last bit. `v` keeps the bits it has where they agree.
    // perf: up to two periods out at these sizes they always agree, which is most calls.
    let short = turn <= 1024.0 && far.abs() <= 512.0 && v.abs() <= 512.0;
    if !(short && (v - far).abs() <= 2.5 * turn) {
        let place = fma(((v - far) / turn).round(), turn, far);
        if (v - place).abs() > EFF_ZERO {
            v = place;
        }
    }
    // Near `2^52` periods out, the count rounds by a period or more, and `v` can still be
    // outside. The place then comes from the remainder.
    if (v < min - EFF_ZERO || v > max + EFF_ZERO) && v.is_finite() {
        v = residue(min, max, turn, far);
    }
    if (v - min).abs() < EFF_ZERO {
        v = min;
    }
    if (v - max).abs() < EFF_ZERO {
        v = max;
    }
    v
}

/// The value of `[min, max]` that is whole periods from `v`, a value outside of it. The remainders are
/// exact, `v - min` need not be: its rounding far out can be a period. Whole periods from `min`
/// it is `min` from below and `max` from above, as [`turned_in`] has it.
// perf: rare, and kept out of the callers, whose ordinary path is slower with it inside
#[cold]
#[inline(never)]
fn residue(min: f64, max: f64, period: f64, v: f64) -> f64 {
    let near = v % period;
    // how far past `min`, in `(-2 period, 2 period)`, with what its sum lost
    let (mut past, lost) = two_sum(near, -(min % period));
    if past >= period {
        past -= period;
    }
    for _ in 0..2 {
        if past < 0.0 {
            past += period;
        }
    }
    if past == 0.0 {
        // just short of a whole period, or whole periods
        return if lost < 0.0 || (lost == 0.0 && v > max) {
            max
        } else {
            min
        };
    }
    if min <= near && near <= max {
        return near;
    }
    (min + past).clamp(min, max)
}

/// `v` moved by the whole periods to `[min, max]`, in one step: a value below lands in
/// `[min, max)`, one above in `(min, max]`, as upstream's one-period-a-time loop leaves them,
/// which never ended for a value many periods out.
fn turned_in(min: f64, max: f64, period: f64, v: f64) -> f64 {
    let mut v = v;
    // The count is the fewest periods that reach the interval to within `EFF_ZERO`, where
    // the loop stopped: the quotient's rounding can make its ceiling one too many.
    if v < min {
        let mut k = ((min - v) / period).ceil();
        if k > 1.0 && v + (k - 1.0) * period >= min - EFF_ZERO {
            k -= 1.0;
        }
        v += k * period;
    } else if v > max {
        let mut k = ((v - max) / period).ceil();
        if k > 1.0 && v - (k - 1.0) * period <= max + EFF_ZERO {
            k -= 1.0;
        }
        v -= k * period;
    }
    // The product's rounding can leave `v` just past an end: one period more at most.
    if v < min - EFF_ZERO {
        v += period;
    } else if v > max + EFF_ZERO {
        v -= period;
    }
    v
}

/// `a` and `b` in order, swapped when `a > b` (the ends `SmExtent1d(double, double)` holds).
fn ordered(a: f64, b: f64) -> (f64, f64) {
    if a > b { (b, a) } else { (a, b) }
}

/// An N-dimensional box of intervals (`SmExtentNd`).
#[derive(Debug, Clone, PartialEq)]
pub struct ExtentNd {
    extents: Vec<Extent1d>,
}

impl ExtentNd {
    /// The box of `extents`, one interval per dimension (`SmExtentNd(ULONG)`, then each
    /// interval set).
    #[must_use]
    pub const fn new(extents: Vec<Extent1d>) -> Self {
        Self { extents }
    }

    /// Number of dimensions.
    #[must_use]
    pub fn dimension(&self) -> usize {
        self.extents.len()
    }

    /// Interval `i` (`operator[] const`).
    #[must_use]
    pub fn get(&self, i: usize) -> Option<Extent1d> {
        self.extents.get(i).copied()
    }

    /// Mutable interval `i` (`operator[]`).
    pub fn get_mut(&mut self, i: usize) -> Option<&mut Extent1d> {
        self.extents.get_mut(i)
    }

    /// Clamps (or, where `periodic[i]`, wraps) each `values[i]` to interval `i`
    /// (`ClampVector`).
    ///
    /// As upstream, `clamped` and `counts` are resized to the dimension keeping their
    /// existing prefix and zero-filling, and `counts[i]` is incremented when a non-periodic value moved by
    /// more than `EFF_ZERO`. Returns true when at least one value was clamped.
    /// Fails when `values` or `periodic` is shorter than the dimension.
    pub fn clamp_vector(
        &self,
        values: &[f64],
        periodic: Option<&[bool]>,
        clamped: &mut Vec<f64>,
        mut counts: Option<&mut Vec<u64>>,
    ) -> Result<bool> {
        let dim = self.extents.len();
        if values.len() < dim || periodic.is_some_and(|p| p.len() < dim) {
            return Err(NumError::InvalidInput {
                operation: "geom::extent1d::ExtentNd::clamp_vector",
                reason: Invalid::SizeMismatch,
            });
        }
        let mut rtn = false;
        clamped.resize(dim, 0.0);
        if let Some(c) = counts.as_deref_mut() {
            c.resize(dim, 0);
        }
        for (i, (ext, &value)) in self.extents.iter().zip(values).enumerate() {
            let is_periodic = periodic.and_then(|p| p.get(i)).copied().unwrap_or(false);
            let Some(slot) = clamped.get_mut(i) else {
                continue;
            };
            if is_periodic {
                *slot = ext.periodic_wrap(value);
            } else if let Some(c) = counts.as_deref_mut() {
                if ext.contains_value(value, 0.0) {
                    *slot = value;
                } else {
                    let tmp = ext.clamp_value(value);
                    *slot = tmp;
                    if (tmp - value).abs() > EFF_ZERO {
                        if let Some(n) = c.get_mut(i) {
                            *n = n.wrapping_add(1);
                        }
                        rtn = true;
                    }
                }
            } else {
                let tmp = ext.clamp_value(value);
                if (tmp - value).abs() > EFF_ZERO {
                    rtn = true;
                }
                *slot = tmp;
            }
        }
        Ok(rtn)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Near `2^52` periods out one count of the periods is not exact, and one period still
    /// changes the value: the answer is in the interval all the same.
    #[test]
    fn periodic_wrap_ends_in_the_interval_from_far_out() {
        let e = Extent1d::new(-0.626_880_570_431_004_4, 0.626_880_570_431_004_4).unwrap();
        let far = 5_646_439_963_011_533.0;
        assert_ne!(far + e.length(), far);
        for v in [far, -far, far + 1.0, far - 1.0] {
            let w = e.periodic_wrap(v);
            assert!(e.contains_value(w, EFF_ZERO), "{v} gives {w}");
        }
        // One period does not change this value: it comes back.
        assert_eq!(e.periodic_wrap(1e19), 1e19);
        // The periods up to this value are longer than the largest double.
        let long = Extent1d::new(0.0, 1e300).unwrap();
        assert_eq!(long.periodic_wrap(f64::MIN), f64::INFINITY);
    }

    /// A value that the count brings into the interval at once has its place too, where the
    /// periods' product rounds and where the ends `[min, min + period]` round to another
    /// distance than the period. The places are worked out in fractions.
    #[test]
    fn a_value_the_count_brings_in_is_at_its_place() {
        for (m, v, place) in [
            (0.7, 140_737_582_803_238.6, 0.202_678_577_420_471_13),
            (0.9, 2_251_804_481_914_228.5, 0.244_444_329_271_660_04),
        ] {
            let e = Extent1d::new(-m, m).unwrap();
            for (v, place) in [(v, place), (-v, -place)] {
                let w = e.periodic_wrap(v);
                assert!((w - place).abs() < 1e-15, "{v} gives {w}");
            }
        }
        // A million periods of 1 below 1023.600 000 056 8, which is past the end.
        let e = Extent1d::new(1023.1, 1023.6).unwrap();
        let v = -998_976.399_999_943_2;
        assert!(!e.contains_periodic_value(v, 1.0, 1e-9).contained);
        let held = e.contains_periodic_value(v, 1.0, 1e-7);
        assert!(held.contained && held.periodic_value == 1_023.600_000_056_787_4);
    }

    /// One period up from beside the start of a long interval rounds past its end, and the period
    /// taken off again leaves a small number that is not the value's place.
    #[test]
    fn a_small_value_wraps_to_its_place_in_a_long_interval() {
        let long = Extent1d::new(-4.5, 18_014_398_509_481_982.0).unwrap();
        assert_eq!(long.periodic_wrap(-4.6), 18_014_398_509_481_982.0);
    }

    /// Where `min - tol` rounds to `min`, a copy on or beside an end is told by its exact distance;
    /// so is the copy a period over, where the first is at the other end. The answers are worked
    /// out in fractions.
    #[test]
    fn a_copy_beside_an_end_is_told_by_its_exact_distance() {
        for (lo, hi, v, period, tol, contained) in [
            (
                100_000_000.1,
                100_000_000.2,
                100_000_000.07,
                0.01,
                1e-9,
                true,
            ),
            (0.0, 1.0, 6.500_001, 1.1, 1e-6, true),
            (0.0, 1.0, 23.000_000_01, 1.1, 1e-8, true),
            // a period that is large beside the ends: the place rounds at its size
            (
                6.699_927_336_096_501,
                6.699_927_336_096_501,
                -1_919_102.793_552_89,
                383_821.898_696_045_2,
                4.085_064_874_534_664_5e-11,
                true,
            ),
            (
                -0.000_363_958_861_899_112_63,
                345.606_597_856_807_6,
                -0.002_752_123_420_285_275_7,
                68_736.397_499_993_85,
                0.002_388_164_554_551_342_3,
                false,
            ),
            // at the tolerance above the start's copy one period up
            (0.0, 0.25, 1.000_000_1, 1.0, 1e-7, true),
            (0.0, 0.25, 1.1, 1.0, 0.1, true),
            (
                -4_338_114.011_467_238,
                -4_338_108.179_890_603,
                -4_337_525.400_529_412,
                17.836_695_085_682_667,
                1.36e-9,
                true,
            ),
            (
                -375.360_919_331_322_07,
                -367.820_360_908_470_04,
                -4.923_217_344_599_85,
                8.064_380_968_086_004,
                1.7e-14,
                true,
            ),
            (
                -161_643.008_717_303_3,
                -161_519.105_321_444_5,
                -173_537.734_719_746_46,
                123.903_395_858_782_74,
                4.396_709_863_455_804_4e-13,
                true,
            ),
            (3.0, 4.0, 2.225_073_858_507_201e-308, 1e-6, 1e-161, true),
            (
                0.233_540_937_912_579_74,
                0.250_000_000_000_000_33,
                2.573_293_455_267_774_4e-41,
                0.050_000_000_000_000_07,
                2.775_557_561_562_891_4e-17,
                true,
            ),
            (10.0, 10.0, -1.0, 1e-12, 1.234_56e-61, false),
            (
                -134.508_972_803_262,
                -134.508_972_803_262,
                -1_133.710_700_324_109_7,
                999.201_727_520_847_7,
                8.446_018_552_361_512e-16,
                false,
            ),
        ] {
            let e = Extent1d::new(lo, hi).unwrap();
            let c = e.contains_periodic_value(v, period, tol);
            assert_eq!(c.contained, contained, "{v} by {period} in [{lo}, {hi}]");
            if contained {
                let (at, limits) = (c.periodic_value, lo - tol..=hi + tol);
                assert!(limits.contains(&at), "{at} for {v} by {period}");
            }
        }
    }

    /// Past `2^53` periods out, the count of the periods and the counts beside it are one double.
    /// The copies at an end are found there too, and one that is past the tolerance is not.
    #[test]
    fn a_copy_at_an_end_is_found_where_the_count_is_not_exact() {
        for (lo, hi, v, period, tol, place) in [
            (1.5, 2.0, 36_028_797_018_963_964.0, 2.5, 1e-12, Some(1.5)),
            (1.5, 2.0, -36_028_797_018_963_964.0, 2.5, 1e-12, None),
            (1.5, 2.0, -36_028_797_018_963_968.0, 2.5, 1e-12, Some(2.0)),
            (0.0, 0.0, 11_251_408_322_657_126.0, 1.0, 1e-12, Some(0.0)),
        ] {
            let e = Extent1d::new(lo, hi).unwrap();
            let c = e.contains_periodic_value(v, period, tol);
            assert_eq!(c.contained.then_some(c.periodic_value), place, "{v}");
        }
    }

    /// Where a period is less than the last bit of the interval's ends, the start has a remainder
    /// of its own: a copy is told by the two remainders. The answers are worked out in fractions.
    #[test]
    fn a_copy_is_found_in_an_interval_many_periods_out() {
        let a = 54_043_195_528_445_976.0;
        for (hi, v, tol, contained) in [
            (a, 6.0, 4.5, true),
            (a, 6.0, 1e-3, true),
            (a, 7.0, 0.999, false),
            (a, 7.0, 1.0, true),
            (a, 5.0, 0.999, false),
            (a + 8.0, 5.0, 1e-3, true),
            (a, 8.0, 1.999, false),
            (a, 8.0, 2.0, true),
        ] {
            for scale in [1.0, 1.0 / (1_u64 << 30) as f64] {
                for sign in [1.0, -1.0] {
                    let ends = [a * scale * sign, hi * scale * sign];
                    let e = Extent1d::new(ends[0].min(ends[1]), ends[0].max(ends[1])).unwrap();
                    for period in [5.0 * scale, -5.0 * scale] {
                        let c = e.contains_periodic_value(v * scale * sign, period, tol * scale);
                        assert_eq!(c.contained, contained, "{v} in {e:?}, {tol}");
                        let limits = e.min() - tol * scale..=e.max() + tol * scale;
                        assert!(!contained || limits.contains(&c.periodic_value));
                    }
                }
            }
        }
    }

    /// The sign of a period has no meaning: the answers, and the distances, are those of its size.
    #[test]
    fn a_negative_period_is_read_by_its_size() {
        // one that overflows from the start is left as given: the place is a number
        let far = Extent1d::new(1e300, 1e300).unwrap();
        let c = far.contains_periodic_value(0.5, -f64::MAX, 1e-12);
        assert!(!c.contained && c.periodic_value == 0.5);
        for e in [[0.0, 0.25], [-3.0, 4.5], [0.0, 1.0]] {
            let e = Extent1d::new(e[0], e[1]).unwrap();
            for v in [-7.0, -1.0, -0.4, 1.0, 1.2, 1.3, 7.0, 1e6] {
                let read = |p: f64| e.contains_periodic_value(v, p, 1e-12);
                assert_eq!(read(1.0), read(-1.0), "{v}");
            }
            for other in [[-0.9, -0.8], [6.2, 6.4], [2.9, 3.1], [5.0, 8.0]] {
                let other = Extent1d::new(other[0], other[1]).unwrap();
                for at in [AtSeam::Join, AtSeam::Split] {
                    let read = |p: f64| e.intersect_periodic(&other, p, at).unwrap();
                    assert_eq!(read(1.0), read(-1.0), "{other:?}");
                }
            }
        }
        let e = Extent1d::new(0.0, 0.25).unwrap();
        assert!(e.contains_periodic_value(-7.0, -1.0, 1e-12).contained);
    }

    /// An interval of more than a turn meets all of any other, wherever its ends' places fall.
    /// Less than a turn by its exact length leaves a gap, however far out its ends lie: an interval
    /// in the gap meets nothing, one across it is cut by it. Every number here is exact.
    #[test]
    fn an_interval_just_short_of_a_turn_leaves_its_gap() {
        let ext = |e: [f64; 2]| Extent1d::new(e[0], e[1]).unwrap();
        let h = 1.0 / (1_u64 << 20) as f64;
        for scale in [1.0, 1.0 / 1024.0] {
            for out in [0.0, 4_294_967_296.0, -4_294_967_296.0] {
                let arc = ext([(out + h) * scale, (out + 1.0) * scale]);
                let turn = ext([out * scale, (out + 1.0) * scale]);
                for period in [scale, -scale] {
                    for at in [AtSeam::Join, AtSeam::Split] {
                        let met = |a: [f64; 2], b: &Extent1d| {
                            let a = ext(a.map(|x| x * scale));
                            a.intersect_periodic(b, period, at).unwrap()
                        };
                        assert!(met([0.25 * h, 0.5 * h], &arc).is_empty(), "{out} {period}");
                        let part = ext([h * scale, 2.0 * h * scale]);
                        assert_eq!(met([0.5 * h, 2.0 * h], &arc), [part], "{out} {period}");
                        let all = ext([0.25 * h * scale, 0.5 * h * scale]);
                        assert_eq!(met([0.25 * h, 0.5 * h], &turn), [all], "{out} {period}");
                    }
                }
            }
        }
    }

    #[test]
    fn an_interval_of_whole_turns_meets_all_of_another() {
        // one turn as it is stored, a little short, and one longer than that
        let p = 1.258_398_462_913_338_7;
        let a = Extent1d::new(-6.090_013_149_061_908, -4.610_334_765_190_664_5).unwrap();
        let b = Extent1d::new(148_492.594_698_756_47, 148_493.853_097_219_37).unwrap();
        for at in [AtSeam::Join, AtSeam::Split] {
            assert_eq!(a.intersect_periodic(&b, p, at).unwrap(), [a]);
        }
        // one turn, far out, whose ends round apart
        let p = 33.732_620_373_346_03;
        let a = Extent1d::new(89.794_645_537_261_26, 98.227_800_630_597_77).unwrap();
        let b = Extent1d::new(-14_893_840.346_177_563, -14_893_806.613_557_19).unwrap();
        for at in [AtSeam::Join, AtSeam::Split] {
            assert_eq!(a.intersect_periodic(&b, p, at).unwrap(), [a]);
        }
        // a point so far out that a period is within its last bits is a point still
        let point = Extent1d::new(1e16 + 2.0, 1e16 + 2.0).unwrap();
        let arc = Extent1d::new(0.0, 1.0).unwrap();
        assert_eq!(
            arc.intersect_periodic(&point, 5.0, AtSeam::Join),
            Ok(vec![])
        );
        // at a period of about the zero it is told as closed, and cuts where it is split
        let point = Extent1d::new(0.5, 0.5).unwrap();
        let cut = arc.intersect_periodic(&point, 1e-24, AtSeam::Split);
        let halves = [[0.0, 0.5], [0.5, 1.0]].map(|e| Extent1d::new(e[0], e[1]).unwrap());
        assert_eq!(cut, Ok(halves.to_vec()));
        for a in [[0.3, 0.3], [0.0, 0.25], [0.0, 1.0], [0.5, 3.0]] {
            let a = Extent1d::new(a[0], a[1]).unwrap();
            for b in [[7.0, 10.0], [-3.5, -1.0], [0.4, 2.4], [1e6, 1e6 + 1.5]] {
                let b = Extent1d::new(b[0], b[1]).unwrap();
                for at in [AtSeam::Join, AtSeam::Split] {
                    for period in [1.0, -1.0] {
                        let got = a.intersect_periodic(&b, period, at).unwrap();
                        assert_eq!(got, [a], "{b:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn an_interval_longer_than_the_period_meets_every_copy() {
        // 2^40
        const OUT: f64 = 1_099_511_627_776.0;
        let e = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        for at in [AtSeam::Join, AtSeam::Split] {
            for period in [2.0, -2.0] {
                let met = |a: Extent1d, b| a.intersect_periodic(&b, period, at).unwrap();
                assert_eq!(met(e(0.0, 3.0), e(0.5, 1.0)), [e(0.5, 1.0), e(2.5, 3.0)]);
                // a copy across each end, from a value many periods out
                let far = e(OUT - 0.5, OUT + 0.5);
                let want = [e(0.0, 0.5), e(1.5, 2.5), e(3.5, 4.5), e(5.5, 5.75)];
                assert_eq!(met(e(0.0, 5.75), far), want);
                // a point has a copy at both ends of whole periods
                let ends = [0.0, 2.0, 4.0].map(|v| e(v, v));
                assert_eq!(met(e(0.0, 4.0), e(-6.0, -6.0)), ends);
                assert_eq!(met(e(0.5, 3.0), e(1e20, 1e20)), [e(2.0, 2.0)]);
            }
            // the last copy, two turns past the last whole one: the quotient is rounded down
            let last = e(1.119_999_999_999_999_9, 1_174_407.360_000_000_3);
            let half = e(-1.119_999_999_999_999_9, -0.559_999_999_999_999_8);
            let met = last.intersect_periodic(&half, 1.12, at).unwrap();
            assert!(met.len() == 1_048_578 && met[met.len() - 1].max == last.max);
            // more copies than are stored
            let many = e(0.0, 1e15).intersect_periodic(&e(0.25, 0.5), 1.0, at);
            assert!(matches!(many, Err(NumError::Exhausted { .. })), "{many:?}");
            // 2^1021: twice the period of four of it overflows
            let h = f64::from_bits(0x7fc0_0000_0000_0000);
            let huge = e(-2.0 * h, 5.0 * h).intersect_periodic(&e(3.0 * h, 3.0 * h), 4.0 * h, at);
            let want = [-h, 3.0 * h].map(|v| e(v, v));
            assert_eq!(huge.unwrap(), want);
            // a copy that ends past the largest double, remainders whose difference does, and a
            // length that does
            let met = |a: Extent1d, b, p: f64| a.intersect_periodic(&b, p * h, at).unwrap();
            let whole = met(e(0.0, 7.0 * h), e(0.0, 4.0 * h), 6.0);
            assert_eq!(whole, [e(0.0, 4.0 * h), e(6.0 * h, 7.0 * h)]);
            let apart = met(e(-6.0 * h, h), e(4.0 * h, 5.0 * h), 6.5);
            assert_eq!(apart, [e(-2.5 * h, -1.5 * h)]);
            let point = met(e(4.0 * h, 4.5 * h), e(-2.25 * h, -2.25 * h), 2.0);
            assert_eq!(point, Vec::<Extent1d>::new());
            // small intervals in a large period
            let (part, none) = (e(0.0, 100.0), Vec::<Extent1d>::new());
            assert_eq!(met(part, e(50.0, 600.0), 1.0), [e(50.0, 100.0)]);
            assert_eq!(met(part, e(100.5, 600.0), 1.0), none);
            assert_eq!(met(part, e(-600.0, -0.5), 1.0), none);
            assert_eq!(met(part, e(-h, 2.0), 4.0), [e(0.0, 2.0)]);
            for p in [1e18, 1e280] {
                let met = |b| part.intersect_periodic(&b, p, at).unwrap();
                assert_eq!(met(e(-600.0, -0.5)), none);
                assert_eq!(met(e(-600.0, 0.5)), [e(0.0, 0.5)]);
            }
            let long = met(e(-7.0 * h, 7.0 * h), e(0.0, h), 5.0);
            let want = [-5.0, 0.0, 5.0].map(|v| e(v * h, (v + 1.0) * h));
            assert_eq!(long, want);
        }
    }

    /// The places of the ends of a short interval, or of one a hair shorter than the period, are
    /// nearer each other than their rounding.
    #[test]
    fn an_interval_short_or_nearly_a_period_long_keeps_its_side_of_the_seam() {
        let e = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        for at in [AtSeam::Join, AtSeam::Split] {
            let met = |a: Extent1d, b, p: f64| a.intersect_periodic(&b, p, at).unwrap();
            let short = e(30.059_999_999_999_054, 30.059_999_999_999_988);
            let point = met(e(-99.5, -99.1), short, 0.79);
            assert!(matches!(point[..], [p] if p.length() < 1e-11 && (p.min + 99.5).abs() < 1e-11));
            // its ends at the two ends of the period
            let a = e(-2_257.499_000_899_197, -2_233.695_303_776_637);
            let short = e(-1_495.780_692_977_271_9, -1_495.780_692_977_271_7);
            let point = met(a, short, 47.607_394_245_120_22);
            assert!(matches!(point[..], [p] if p.length() < 1e-9 && (p.min - a.min).abs() < 1e-9));
            let a = e(1.232_934_534_388_401_3, 1.455_592_632_805_274);
            let long = e(-6_524.166_860_788_202, -6_523.796_099_436_196_5);
            let all = met(a, long, 0.370_761_352_006_965_5);
            assert!(all[0].min == a.min && all[all.len() - 1].max == a.max);
            assert!(all.windows(2).all(|w| w[1].min - w[0].max < 1e-11));
            // the period from the start to its end as rounded is shorter than the period
            let far = e(-9_007_199_254_740_996.0, -9_007_199_254_740_996.0);
            assert_eq!(met(e(1000.5, 1000.75), far, 1.000_000_000_000_000_2), []);
        }
    }

    #[test]
    fn a_copy_is_met_where_the_period_is_small_beside_an_end() {
        let e = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        for at in [AtSeam::Join, AtSeam::Split] {
            for sign in [1.0, -1.0] {
                let met = |a: Extent1d, b, p: f64| a.intersect_periodic(&b, sign * p, at).unwrap();
                let quarter = e(0.0, 0.25);
                // whole periods out: the start, however far
                for out in [1.0, -3.0, 1e6, -1e20, 1e300] {
                    assert_eq!(met(quarter, e(out, out), 1.0), [e(0.0, 0.0)], "{out}");
                }
                // the period is lost in the start: 1e20 is a whole number of ones
                let (point, none) = (e(1e20, 1e20), Vec::<Extent1d>::new());
                assert_eq!(met(point, e(0.0, 1.0), 1.0), [point]);
                assert_eq!(met(point, e(-0.25, 0.25), 1.0), [point]);
                assert_eq!(met(point, e(0.25, 0.75), 1.0), none);
                // or overflows from it
                assert_eq!(met(e(1e308, 1.2e308), quarter, 1e308), [e(1e308, 1e308)]);
                // a period of about the zero: every value has a copy as near
                assert_eq!(met(quarter, e(0.0, 2e-12), 1e-12), [quarter]);
            }
        }
    }

    /// A value past the tolerance by less than the last bit of `max + tol` is contained. This is
    /// intended: the limit rounds up to the value, and `contains_value` reads it the same way.
    #[test]
    fn a_value_past_a_tolerance_below_the_last_bit_is_contained() {
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let v = 1.0 + f64::EPSILON;
        let c = unit.contains_periodic_value(v, 4.0, 0.75 * f64::EPSILON);
        assert!(c.contained && c.periodic_value == v);
        let c = unit.contains_periodic_value(v, 4.0, 0.25 * f64::EPSILON);
        assert!(!c.contained);
    }

    /// The place in the period is that of the value as given: near `2^52` periods out the count's
    /// product loses it, and a value counted on from there is in the interval but elsewhere. The
    /// places are worked out in whole fractions of the doubles.
    #[test]
    fn a_value_from_far_out_keeps_its_place_in_the_period() {
        let m = 0.626_880_570_431_004_4;
        let far = 5_646_439_963_011_533.0;
        let place = 0.347_665_617_768_466_7;
        let e = Extent1d::new(-m, m).unwrap();
        assert_eq!(e.periodic_wrap(far), place);
        assert_eq!(e.periodic_wrap(-far), -place);
        // the first part of the period does not hold it, one round it does
        let holds = |a: f64, b: f64, v: f64| {
            let part = Extent1d::new(a, b).unwrap();
            part.contains_periodic_value(v, 2.0 * m, 1e-12)
        };
        assert!(!holds(-m, -0.4, far).contained);
        assert!(!holds(-m, -0.4, -far).contained && holds(-m, -0.34, -far).contained);
        assert!(holds(-m, 0.35, far).contained && !holds(-m, 0.34, far).contained);
        // periods that start elsewhere, the last one five on, whose ends are rounded
        assert!(!holds(0.3, 1.2, far + 1.0).contained);
        let on = holds(0.3, 1.35, far + 1.0);
        assert!(on.contained && (on.periodic_value - 1.347_665_617_768_466_7).abs() < 1e-15);
        let on = holds(10.0 * m, 7.11, far + 3.0);
        assert!(on.contained && (on.periodic_value - 7.108_949_040_354_493).abs() < 1e-14);
        assert!(!holds(10.0 * m, 7.1, far + 3.0).contained);
        // just past the start and just short of the end
        for (min, max, v, place) in [
            (
                0.510_666_565_301_063_5,
                3.885_302_706_801_040_6,
                34_149_182_723_689_860.0,
                0.513_577_278_600_062_7,
            ),
            (
                -2.270_428_512_927_379,
                -0.547_560_622_152_792,
                17_295_575_544_663_870.0,
                -2.268_569_485_069_759_8,
            ),
            (
                -1.514_544_679_424_980_2,
                -0.139_730_099_940_282_18,
                15_828_151_872_231_920.0,
                -0.139_746_792_388_089_74,
            ),
            (
                -3.003_369_136_667_306_5,
                -0.296_609_074_612_020_7,
                30_812_825_481_747_140.0,
                -0.296_614_222_946_543_4,
            ),
        ] {
            let w = Extent1d::new(min, max).unwrap().periodic_wrap(v);
            assert!((w - place).abs() < 2e-15, "{v}: {w}");
            let w = Extent1d::new(-max, -min).unwrap().periodic_wrap(-v);
            assert!((w + place).abs() < 2e-15, "-{v}: {w}");
        }
    }

    /// Whole periods from an end, a value from below is `min` and one from above `max`; just to
    /// either side of them it is beside the one or the other.
    #[test]
    fn a_remainder_ends_on_the_side_it_came_from() {
        let far = 6_755_399_441_055_744.0; // 1.5 * 2^52
        for min in [0.0, -1.0, 3.0, 1024.0] {
            let max = min + 2.0;
            let start = min % 2.0;
            assert_eq!(residue(min, max, 2.0, far + start), max);
            assert_eq!(residue(min, max, 2.0, -far + start), min);
            assert_eq!(residue(min, max, 2.0, far + start + 1.0), min + 1.0);
            assert_eq!(residue(min, max, 2.0, -far + start - 1.0), min + 1.0);
        }
        // a quarter past the end and a quarter short of it
        assert_eq!(residue(-1.0, 1.0, 2.0, 1_125_899_906_842_625.25), -0.75);
        assert_eq!(residue(-1.0, 1.0, 2.0, 1_125_899_906_842_624.75), 0.75);
        // short of a whole period by less than the sum of the remainders can hold
        assert_eq!(residue(1.0_f64.next_up(), 3.0, 2.0, -1.0), 3.0);
        assert_eq!(residue(1e-20, 2.0, 2.0, -2.0), 2.0);
    }

    #[test]
    fn construct_and_access() {
        let e = Extent1d::spanning(3.0, 1.0).unwrap();
        assert_eq!((e.min(), e.max()), (1.0, 3.0));
        assert_eq!(e.mid(), 2.0);
        assert_eq!(e.length(), 2.0);
        assert_eq!(Extent1d::spanning(-5.0, 1.0).unwrap().max_dimension(), 5.0);
        assert_eq!(Hull1d::EMPTY.finish(), None);
        assert_eq!(Extent1d::new(1.0, 0.0), None);
        assert_eq!(
            Extent1d::new(0.0, 1.0),
            Some(Extent1d::spanning(1.0, 0.0).unwrap())
        );
        assert!(e.t_left_eval(2.0));
        assert!(!e.t_left_eval(2.5));
    }

    #[test]
    fn add_clamp_snap_evaluate() {
        let e = Extent1d::hull([2.0, f64::NAN, -1.0]).unwrap();
        assert_eq!((e.min(), e.max()), (-1.0, 2.0));
        assert_eq!(e.clamp_value(5.0), 2.0);
        assert_eq!(e.clamp_value(-5.0), -1.0);
        assert_eq!(e.snap_value(1.9, 0.2), 2.0);
        assert_eq!(e.snap_value(0.5, 0.2), 0.5);
        assert_eq!(e.evaluate(0.0), -1.0);
        assert_eq!(e.evaluate(1.0), 2.0);
        assert_eq!(e.evaluate(0.5), 0.5);
        let inv = e.inversion(0.5);
        assert!(inv.is_success());
        assert_eq!(inv.parameter, Some(0.5));
        let out = e.inversion(5.0);
        assert!(!out.is_success());
        assert_eq!(out.parameter, Some(2.0));
        assert_eq!(Extent1d::point(1.0).unwrap().inversion(2.0).parameter, None);
    }

    #[test]
    fn setters() {
        let e = Extent1d::spanning(0.0, 1.0).unwrap();
        assert_eq!(e.with_min(2.0), None);
        assert_eq!(e.with_max(-1.0), None);
        let e = e.with_min(0.5).and_then(|e| e.with_max(0.5));
        assert_eq!(e, Some(Extent1d::point(0.5).unwrap()));
    }

    #[test]
    fn set_operations() {
        let a = Extent1d::spanning(0.0, 2.0).unwrap();
        let b = Extent1d::spanning(1.0, 3.0).unwrap();
        assert_eq!(a.union(b), Extent1d::spanning(0.0, 3.0).unwrap());
        assert_eq!(a.intersect(b), Some(Extent1d::spanning(1.0, 2.0).unwrap()));
        let c = Extent1d::spanning(5.0, 6.0).unwrap();
        assert_eq!(a.intersect(c), None);
        let disjoint = a.intersect_periodic(&c, 0.0, AtSeam::Join).unwrap_err();
        assert_eq!(
            disjoint.failure(),
            Some(&crate::error::NumFailure::Disjoint {
                a: [0.0, 2.0],
                b: [5.0, 6.0]
            })
        );
        // status SM_ERR (1001): every `NumError::Failed` has it
        assert!(matches!(disjoint, NumError::Failed { .. }));
        assert!(a.are_disjoint(&c, 0.0));
        assert!(!a.are_disjoint(&Extent1d::spanning(2.0, 3.0).unwrap(), 0.0));
        assert_eq!(a.distance_from(-1.0), 1.0);
        assert_eq!(a.distance_from(1.0), 0.0);
        assert!(
            Extent1d::spanning(0.5, 1.0)
                .unwrap()
                .is_contained_by(&a, 0.0)
        );
        assert!(a.are_equal(&Extent1d::spanning(0.1, 2.0).unwrap(), -0.2));
        assert!(a.are_same(&Extent1d::spanning(1e-13, 2.0).unwrap()));
    }

    #[test]
    fn expand_scale_negate_translate() {
        let e = Extent1d::spanning(1.0, 3.0).unwrap().expanded(1.0).unwrap();
        assert_eq!((e.min(), e.max()), (0.0, 4.0));
        assert_eq!(e.expanded(-1.0).unwrap(), e);
        assert_eq!(e.shrunk(1.5), Some(Extent1d::spanning(1.5, 2.5).unwrap()));
        assert_eq!(e.shrunk(2.5), None);
        let e = e.expanded_relative(0.5).unwrap();
        assert_eq!((e.min(), e.max()), (-2.0, 6.0));
        let e = e.scaled(-1.0).unwrap();
        assert_eq!((e.min(), e.max()), (-6.0, 2.0));
        let e = e.negated();
        assert_eq!((e.min(), e.max()), (-2.0, 6.0));
        assert_eq!(e.translated(1.0), Extent1d::new(-1.0, 7.0));
    }

    /// No constructor or transform stores ±inf or NaN: each answers `None` (research 63 D1).
    #[test]
    fn ends_are_finite_by_construction() {
        let (inf, nan, big) = (f64::INFINITY, f64::NAN, f64::MAX);
        for v in [inf, -inf, nan] {
            assert_eq!(Extent1d::new(v, 1.0), None);
            assert_eq!(Extent1d::new(0.0, v), None);
            assert_eq!(Extent1d::point(v), None);
            assert_eq!(Extent1d::spanning(v, 0.0), None);
            assert_eq!(Extent1d::spanning(0.0, v), None);
        }
        let e = Extent1d::spanning(-1.0, big).unwrap();
        assert_eq!(e.with_max(inf), None);
        assert_eq!(e.with_min(nan), None);
        assert_eq!(e.translated(big), None);
        assert_eq!(e.translated(nan), None);
        assert_eq!(e.scaled(2.0), None);
        assert_eq!(e.scaled(nan), None);
        assert_eq!(e.expanded(big), None);
        assert_eq!(e.expanded(inf), None);
        assert_eq!(e.expanded_relative(1.0), None);
        assert_eq!(e.shrunk(nan), None);
        assert_eq!(e.shrunk(-big), None);
        // a factor at or below zero, or NaN, leaves the interval as it is
        assert_eq!(e.expanded(nan), Some(e));
        assert_eq!(e.expanded_relative(-1.0), Some(e));
        // a fold is `None` once ±inf was added; NaN is passed over
        assert_eq!(Extent1d::hull([1.0, inf]), None);
        assert_eq!(Extent1d::hull([1.0, nan]), Extent1d::point(1.0));
        // a non-finite period cannot give a piece of an intersection
        let q = Extent1d::spanning(0.0, 1.0).unwrap();
        assert!(q.intersect_periodic(&q, nan, AtSeam::Join).is_err());
        assert!(!q.contains_periodic_value(5.0, nan, -1.0).contained);
    }

    #[test]
    fn classify_and_boundary() {
        let e = Extent1d::spanning(0.0, 1.0).unwrap();
        assert_eq!(e.classify_point(0.0, EFF_ZERO), ExtentPointType::Start);
        assert_eq!(e.classify_point(1.0, EFF_ZERO), ExtentPointType::End);
        assert_eq!(e.classify_point(0.5, EFF_ZERO), ExtentPointType::Inside);
        assert_eq!(e.classify_point(2.0, EFF_ZERO), ExtentPointType::Outside);
        assert_eq!(
            Extent1d::point(0.0).unwrap().classify_point(0.0, EFF_ZERO),
            ExtentPointType::Both
        );
        assert_eq!(e.is_value_on_boundary(1.0, EFF_ZERO), (true, 0.0));
        assert!(Extent1d::point(1.0).unwrap().is_degenerate(0.0));
    }

    #[test]
    fn periodic() {
        let e = Extent1d::spanning(0.0, 2.0).unwrap();
        assert_eq!(e.periodic_wrap(4.5), 0.5);
        assert_eq!(e.periodic_wrap(-1.0), 1.0);
        // Whole periods out: below lands on `min`, above on `max`.
        assert_eq!(e.periodic_wrap(-4.0), 0.0);
        assert_eq!(e.periodic_wrap(6.0), 2.0);
        // One period out by a quotient that rounds above 1 still takes one step.
        let e = Extent1d::spanning(-1.0, 0.945_266_454_097_540_8).unwrap();
        assert_eq!(e.periodic_wrap(-2.945_266_454_097_541), -1.0);
        // Many periods out wraps in one step (the period-at-a-time loop never ended).
        let short = Extent1d::spanning(0.0, 1e-6).unwrap();
        for v in [1e9, -1e9, 12_345.678_9] {
            let w = short.periodic_wrap(v);
            assert!((0.0..=1e-6).contains(&w), "{v} wrapped to {w}");
        }
        let full = Extent1d::spanning(0.0, 360.0).unwrap();
        let r = full
            .intersect_periodic(
                &Extent1d::spanning(-90.0, 90.0).unwrap(),
                360.0,
                AtSeam::Join,
            )
            .unwrap_or_default();
        assert_eq!(r, vec![Extent1d::spanning(-90.0, 90.0).unwrap()]);
        let r = full
            .intersect_periodic(
                &Extent1d::spanning(-90.0, 90.0).unwrap(),
                360.0,
                AtSeam::Split,
            )
            .unwrap_or_default();
        assert_eq!(
            r,
            vec![
                Extent1d::spanning(0.0, 90.0).unwrap(),
                Extent1d::spanning(270.0, 360.0).unwrap()
            ]
        );
        let q = Extent1d::spanning(0.0, 90.0).unwrap();
        let c = q.contains_periodic_value(370.0, 360.0, -1.0);
        assert!(c.contained);
        assert_eq!(c.periodic_value, 10.0);
        assert_eq!(q.clamp_periodic_value(200.0, 360.0, -1.0), 90.0);
        assert!(full.is_closed(360.0));
        assert!(q.is_value_on_periodic_boundary(360.0, 360.0, EFF_ZERO).0);
        assert!(q.are_disjoint_periodic(&Extent1d::spanning(100.0, 200.0).unwrap(), 360.0, -1.0));
        assert!(
            q.intersect_periodic(
                &Extent1d::spanning(100.0, 200.0).unwrap(),
                0.0,
                AtSeam::Join
            )
            .is_err()
        );
    }

    #[test]
    fn issue_1518_value_past_start_moves_down_a_period() {
        // An interval shorter than the tolerance (1e-4 degrees), and a value 3e-5 past
        // its start given a period up: the C++ returns the start (-10).
        let q = Extent1d::spanning(-10.0, -10.0 + 7.0e-5).unwrap();
        let v = 350.0 + 3.0e-5;
        let c = q.contains_periodic_value(v, 360.0, -1.0);
        assert!(c.contained);
        assert_eq!(c.periodic_value, v - 360.0);
        assert!((c.dist_to_min - 3.0e-5).abs() < 1e-12);
        assert_eq!(q.clamp_periodic_value(v, 360.0, -1.0), v - 360.0);

        // a value within the tolerance below the start keeps its place a period down
        // (the C++: the start, 0)
        let r = Extent1d::spanning(0.0, 90.0).unwrap();
        let w = 360.0 - 5.0e-5;
        let c = r.contains_periodic_value(w, 360.0, -1.0);
        assert!(c.contained);
        assert_eq!(c.periodic_value, w - 360.0);
        // its distance to the start is a distance, not the signed offset -5e-5
        assert!((c.dist_to_min - 5.0e-5).abs() < 1e-12, "{}", c.dist_to_min);
    }

    #[test]
    fn clamp_vector() {
        let nd = ExtentNd::new(vec![
            Extent1d::spanning(0.0, 1.0).unwrap(),
            Extent1d::spanning(0.0, 2.0).unwrap(),
            Extent1d::spanning(-5.0, 5.0).unwrap(),
        ]);
        let mut out = vec![9.0];
        let mut counts = vec![5];
        let r = nd.clamp_vector(
            &[2.0, 3.0, 4.0],
            Some(&[false, true, false]),
            &mut out,
            Some(&mut counts),
        );
        assert_eq!(r.ok(), Some(true));
        assert_eq!(out, vec![1.0, 1.0, 4.0]);
        assert_eq!(counts, vec![6, 0, 0]);
        assert!(nd.clamp_vector(&[1.0], None, &mut out, None).is_err());
        assert_eq!(nd.get(5), None);
    }
}
