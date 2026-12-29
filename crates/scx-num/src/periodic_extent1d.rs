// Moved from solidcore `solidcore/crates/solidcore/src/geom/periodic_extent1d.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: `source/SMLib/inc/SmPeriodicExtent1d.h`,
// `source/SMLib/src/SmPeriodicExtent1d.cpp`.
// Changes: errors are `NumError`; paths.
//! Intervals on a periodic 1D domain `[0, period]` (closed-curve parameters, angles):
//! seam-crossing intervals, full-period and empty extents, containment, disjointness
//! and interval growth across the seam.
//!
//! Upstream: `source/SMLib/inc/SmPeriodicExtent1d.h`, `source/SMLib/src/SmPeriodicExtent1d.cpp`.
//!
//! | Rust                                     | Upstream                                         |
//! |------------------------------------------|--------------------------------------------------|
//! | [`PeriodicExtent1d`]                     | `SmPeriodicExtent1d`                             |
//! | [`PeriodicExtent1d::full`]               | `SmPeriodicExtent1d(double dPeriod)`             |
//! | `Clone`/`Copy`, drop                     | copy constructor, `~SmPeriodicExtent1d`          |
//! | [`PeriodicExtent1d::from_parts`]         | direct member initialisation (no upstream fn)    |
//! | [`PeriodicExtent1d::min`], [`PeriodicExtent1d::max`] | `GetMin`, `GetMax`                   |
//! | [`PeriodicExtent1d::period`]             | `GetPeriod`                                      |
//! | [`PeriodicExtent1d::set_full_period`]    | `SetFullPeriod`                                  |
//! | [`PeriodicExtent1d::is_empty`]           | `IsEmpty`                                        |
//! | [`PeriodicExtent1d::is_full_period`]     | `IsFullPeriod`, `GetFullPeriod`                  |
//! | [`PeriodicExtent1d::crosses_seam`]       | `CrossesSeam`                                    |
//! | [`PeriodicExtent1d::map_value`]          | `MapValue`                                       |
//! | [`PeriodicExtent1d::normalize_value`]    | `NormalizeValue`                                 |
//! | [`PeriodicExtent1d::complement`]         | `Compliment`                                     |
//! | [`PeriodicExtent1d::add_interval`]       | `AddInterval`                                    |
//! | [`PeriodicExtent1d::contains_value`]     | `ContainsValue`                                  |
//! | [`PeriodicExtent1d::set_min_max`]        | `SetMinMax`                                      |
//! | [`PeriodicExtent1d::is_contained_by`]    | `IsContainedBy`                                  |
//! | [`PeriodicExtent1d::are_disjoint`]       | `AreDisjoint`                                    |
//! | [`PeriodicExtent1d::mid`]                | `GetMid`                                         |
//! | `is_contained` (private)                 | `SM_IS_CONTAINED` macro (`SmMath.h`)             |
//!
//! Deviations:
//! - `SmStatus` returns become `Result<()>`: `SM_ERR` is
//!   a [`NumFailure`](crate::error::NumFailure) with status 1001, `SM_ERR_INVALID_INPUT` is
//!   [`NumError::InvalidInput`]. [`PeriodicExtent1d::add_interval`] leaves the extent
//!   unchanged on error (as upstream). [`PeriodicExtent1d::set_min_max`] updates the
//!   extent even when it returns `InvalidInput`, exactly as upstream does.
//! - `SetMinMax`'s optional `double*` period is an `Option<f64>`.
//! - `SM_ASSERT*` / `SM_ASSERT_VALID_NO_STREAM` checks and `SE(...)` logging are
//!   compiled out upstream (release build) and omitted.
//! - The upstream `m_bFullPeriod` is an `int`; every assignment in this unit stores 0
//!   or 1, so it is a `bool` here.
//! - Only the functions owned by unit `geom.periodic_extent1d` are ported; the rest of
//!   the class (`Invert`, `AddValue`, `Union`, `Intersect`, `Subtract`, the 3-argument
//!   constructor, ...) is unused upstream.
//! - `add_interval` adding to an empty extent sets `min = from`, `max = to` and
//!   `full_period = false` unless the interval spans the full period (WR-6); upstream
//!   reads the empty extent's own `max - min` and takes the full period.
//! - `add_interval` with an extent and a span that both cross the seam takes the full period
//!   where their other ends meet, to the period's scaled zero. Upstream takes it only where
//!   they overlap by more, and gives the point where they meet.
//! - `add_interval` when only one side crosses the seam tests `to < self.min - sz` (matching
//!   its disjointness and full-period guards) instead of `to < self.min`; upstream collapses
//!   valid unions whose span ends within `sz` below `self.min`.
//! - `contains_value` for a seam-crossing extent widens `self.min` outward (`value > self.min - sz`)
//!   just like the non-crossing branch; upstream wrote `self.min + sz`, excluding `self.min`.
//! - `set_min_max` sets `full_period = (self.period - (self.max - self.min)) < sz` without
//!   `.abs()`; upstream's `.abs()` marks a zero-length seam point `[period, 0]` as full.
//! - `is_contained_by` returns `true` when `self` is empty and `false` when `self` is full
//!   and `other` is not; upstream omitted `self.is_empty()`, letting empty `[BIG_DOUBLE, -BIG_DOUBLE]`
//!   take the seam-crossing branch.
//! - `add_interval` sets the full period where two spans that do not cross the seam run together
//!   from `0` to `period`, and where the union leaves out no more than `sz`, wherever on the circle:
//!   upstream gives `[0, period]` without the flag, an extent with a gap or a point, and takes a span
//!   that leaves out up to `sz` at each side of the seam for the whole circle.
//! - `add_interval` to the point on the seam stored as `[0, period]` without the flag adds to that
//!   point; upstream takes the extent for the whole circle.
//! - `set_min_max` stores a point whose ends agree the wrong way round with its ends in order;
//!   upstream stores them as given, and `add_interval` and `mid` then take it for a span across
//!   the seam.
//! - `complement` of the point on the seam `[period, 0]` is the full period, as of any other
//!   point; upstream swaps the ends.

use crate::error::NumFailure;
use crate::error::{Invalid, NumError, Result};
use crate::math::BIG_DOUBLE;
use crate::tol::{self, ScaledZero};

/// An interval on the periodic domain `[0, period]` (`SmPeriodicExtent1d`).
///
/// - `min < max`: the interval `[min, max]`, not containing the seam.
/// - `min > max`: crosses the seam, `[min, period]` plus `[0, max]`.
/// - `min == max`: a single point.
/// - `min > max` by less than the period's scaled zero: the pair alone does not say whether it is a
///   point or all of the circle but the part between. [`Self::set_min_max`] is told, and stores the
///   point with its ends in order (`min < max`) and the other as the full period; a span given to
///   [`Self::add_interval`] has a direction, and is the full period. Such a pair is stored only by
///   [`Self::from_parts`], unchecked: `add_interval` then takes it for a span, while
///   [`Self::contains_value`] and [`Self::complement`] take it for a point, as upstream does.
/// - `min == 0`, `max == period`: the full period when [`Self::is_full_period`],
///   otherwise a point on the seam. Only [`Self::from_parts`] makes the latter, and only
///   [`Self::add_interval`] takes it for that point: the rest read its ends as they stand,
///   as upstream does.
/// - `min == period`, `max == 0`: the point on the seam, for every method.
/// - Empty: `min == BIG_DOUBLE`, `max == -BIG_DOUBLE`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PeriodicExtent1d {
    min: f64,
    max: f64,
    period: f64,
    full_period: bool,
}

/// Which of the extent and the added span cross the seam, in
/// [`PeriodicExtent1d::add_interval`] (upstream's case 2, only the extent crossing, is
/// swapped into [`SeamCase::SpanOnly`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SeamCase {
    /// Case 0: neither crosses.
    Neither,
    /// Case 1: only the added span crosses.
    SpanOnly,
    /// Case 3: both cross.
    Both,
}

/// `SM_IS_CONTAINED(c, a, b)`: `c` inside or on `[a, b]` (either order), widened by
/// `SmTol::GetScaledZero(a, b)`.
fn is_contained(c: f64, a: f64, b: f64) -> bool {
    let tz = tol::scaled_zero([a, b]);
    ((a <= c + tz) && (c - tz <= b)) || ((b <= c + tz) && (c - tz <= a))
}

impl PeriodicExtent1d {
    /// The extent covering the whole period `[0, period]`
    /// (`SmPeriodicExtent1d(double dPeriod)`).
    #[must_use]
    pub fn full(period: f64) -> Self {
        Self {
            min: 0.0,
            max: period,
            period,
            full_period: true,
        }
    }

    /// An extent with exactly these members, unchecked (upstream code and its friend
    /// tests assign `m_dMin`, `m_dMax`, `m_dPeriod`, `m_bFullPeriod` directly).
    #[must_use]
    pub fn from_parts(min: f64, max: f64, period: f64, full_period: bool) -> Self {
        Self {
            min,
            max,
            period,
            full_period,
        }
    }

    /// Interval start (`GetMin`).
    #[must_use]
    pub fn min(&self) -> f64 {
        self.min
    }

    /// Interval end (`GetMax`).
    #[must_use]
    pub fn max(&self) -> f64 {
        self.max
    }

    /// The period (`GetPeriod`).
    #[must_use]
    pub fn period(&self) -> f64 {
        self.period
    }

    /// Sets the full-period flag when `full_period` is true; `false` is ignored
    /// (`SetFullPeriod`).
    pub fn set_full_period(&mut self, full_period: bool) {
        if full_period {
            self.full_period = true;
        }
    }

    /// True for the empty extent `[BIG_DOUBLE, -BIG_DOUBLE]` (`IsEmpty`).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.min == BIG_DOUBLE && self.max == -BIG_DOUBLE
    }

    /// True when the extent covers the whole period (`IsFullPeriod`).
    #[must_use]
    pub fn is_full_period(&self) -> bool {
        self.full_period
    }

    /// True when the interval crosses the seam, `max < min` (`CrossesSeam`).
    #[must_use]
    pub fn crosses_seam(&self) -> bool {
        self.max < self.min
    }

    /// Maps `location` into the primary period (`MapValue`); same as
    /// [`Self::normalize_value`].
    #[must_use]
    pub fn map_value(&self, location: f64) -> f64 {
        self.normalize_value(location)
    }

    /// Maps `value` into `[0, period]` by at most one period, snapping values within
    /// the period's scaled zero of `0` or `period` onto them; `0` for an empty extent
    /// (`NormalizeValue`).
    #[must_use]
    pub fn normalize_value(&self, value: f64) -> f64 {
        let sz = self.period.scaled_zero();

        // clamp value to [0 period]
        let value = if value.abs() < sz {
            0.0
        } else if (value - self.period).abs() < sz {
            self.period
        } else {
            value
        };

        // for empty sets - just return 0.0
        if self.is_empty() {
            return 0.0;
        }

        // map value to Ivl:[0 period] by one period
        if value < 0.0 {
            value + self.period
        } else if value > self.period {
            value - self.period
        } else {
            value
        }
    }

    /// Replaces the extent by its complement (`Compliment`): empty becomes full, full
    /// becomes empty, a point becomes full, otherwise `min` and `max` swap.
    pub fn complement(&mut self) {
        // empty set
        if self.is_empty() {
            self.set_full();
            return;
        }

        if self.full_period {
            // Given Full Period, Return empty set
            self.full_period = false;
            self.min = BIG_DOUBLE;
            self.max = -BIG_DOUBLE;
        } else if tol::in_tol(self.max - self.min, self.period.scaled_zero())
            || tol::in_tol(self.min - self.max - self.period, self.period.scaled_zero())
        {
            // Given Point Interval (including a zero-length seam point [period, 0]), Return Full Interval
            self.set_full();
        } else {
            core::mem::swap(&mut self.min, &mut self.max);
        }
    }

    /// Extends the extent to include the span from `from` to `to`, moving forward
    /// (increasing, across the seam if needed) when `forward`, else backward
    /// (`AddInterval`). A span that leaves out no more than the period's scaled zero is the full
    /// period, so one from `v` forward to a little less than `v` is not a point. Adding any other
    /// to an empty extent sets `min = from`, `max = to` and `full_period = false` (WR-6).
    ///
    /// # Errors
    ///
    /// a [`NumFailure`](crate::error::NumFailure) with status 1001 (`SM_ERR`) when `from` or `to` is outside
    /// `[0, period]`, or when the span is disjoint from the extent (the union is not an
    /// interval). The extent is unchanged then.
    pub fn add_interval(&mut self, from: f64, to: f64, forward: bool) -> Result<()> {
        const OP: &str = "geom::periodic_extent1d::PeriodicExtent1d::add_interval";
        let (mut from, mut to) = (from, to);

        // check input
        if !is_contained(from, 0.0, self.period) || !is_contained(to, 0.0, self.period) {
            return Err(NumError::failed(
                OP,
                NumFailure::SpanOutsidePeriod {
                    from,
                    to,
                    period: self.period,
                },
            ));
        }

        // when forward is false, swap [from to] to make all cases forward
        if !forward {
            core::mem::swap(&mut to, &mut from);
        }

        let sz = self.period.scaled_zero();
        let mut swapped = false; // remember switching case 2 into case 1

        // check for Full Period intervals
        if self.is_full_period() || self.is_whole(from, to) {
            self.set_full();
            return Ok(());
        }

        // empty sets
        if self.is_empty() {
            self.min = from;
            self.max = to;
            self.full_period = false;
            return Ok(());
        }

        // An unflagged `[0, period]` represents the seam point (not full coverage). Normalise it
        // to the crossing seam-point form `[period, 0]` before merging so `SeamCase::Neither`
        // cannot promote it to `full_period = true` when adding the same seam point.
        // Only what `set_min_max` would mark full is that point: an extent whose ends are near the
        // seam and leave `sz` or more of the circle out is nearly all of it.
        let orig_seam_point = tol::in_tol(self.min, sz)
            && tol::in_tol(self.max - self.period, sz)
            && self.period - (self.max - self.min) < sz;
        let (orig_min, orig_max) = (self.min, self.max);
        if orig_seam_point {
            self.min = self.period;
            self.max = 0.0;
        }

        // upstream case 0) min < max && from < to; 1) min < max && from > to;
        //               2) min > max && from < to; 3) min > max && from > to
        // `!(a <= b)`, i.e. also true for NaN, as upstream's `(a <= b) ? 0 : n`.
        let not_le = |a: f64, b: f64| a > b || a.is_nan() || b.is_nan();
        let case = match (not_le(self.min, self.max), not_le(from, to)) {
            (false, false) => SeamCase::Neither,
            (false, true) => SeamCase::SpanOnly,
            (true, false) => {
                // map case 2 into 1
                core::mem::swap(&mut self.min, &mut from);
                core::mem::swap(&mut self.max, &mut to);
                swapped = true;
                SeamCase::SpanOnly
            }
            (true, true) => SeamCase::Both,
        };

        match case {
            SeamCase::Neither => {
                // disjoint cases
                if (to < self.min - sz) || (from > self.max + sz) {
                    (self.min, self.max) = (orig_min, orig_max);
                    return Err(NumError::failed(
                        OP,
                        NumFailure::Disjoint {
                            a: [orig_min, orig_max],
                            b: [from, to],
                        },
                    ));
                }
                if from < self.min {
                    self.min = from;
                }
                if to > self.max {
                    self.max = to;
                }
                if self.is_whole(self.min, self.max) {
                    self.set_full();
                }
            }
            SeamCase::SpanOnly => {
                // disjoint case
                if (from > self.max + sz) && (to < self.min - sz) {
                    // the extent and the span as the caller gave them (case 2 swapped them)
                    let span = if swapped {
                        [self.min, self.max]
                    } else {
                        [from, to]
                    };
                    (self.min, self.max) = (orig_min, orig_max);
                    return Err(NumError::failed(
                        OP,
                        NumFailure::Disjoint {
                            a: [orig_min, orig_max],
                            b: span,
                        },
                    ));
                }
                // full case (closed at the tolerance boundary so equality cannot fall through)
                if (from <= self.max + sz) && (to >= self.min - sz) {
                    self.set_full();
                    return Ok(());
                }
                if to < self.min - sz {
                    if from < self.min {
                        self.min = from;
                    }
                    self.max = to;
                } else {
                    self.min = from;
                    if to > self.max {
                        self.max = to;
                    }
                }
                // what is left out is no more than the tolerance
                if self.min > self.max && self.is_whole(self.min, self.max) {
                    self.set_full();
                }
            }
            SeamCase::Both => {
                if from < self.min {
                    self.min = from;
                }
                if to > self.max {
                    self.max = to;
                }
                if self.min <= self.max + sz {
                    // full case, also where the ends only meet (upstream: a point)
                    self.set_full();
                    return Ok(());
                }
            }
        }

        Ok(())
    }

    /// Whether the span forward from `min` to `max` leaves out no more of the circle than the
    /// period's scaled zero `z`: between `max` and `min` where it crosses the seam, else before
    /// `min` and after `max` together, written alike so that both agree where that is `z` exactly.
    fn is_whole(&self, min: f64, max: f64) -> bool {
        let sz = self.period.scaled_zero();
        if min > max {
            return min <= max + sz;
        }
        // the ends each at theirs, which a negative period needs
        tol::in_tol(min, 2.0 * sz)
            && tol::in_tol(max - self.period, 2.0 * sz)
            && self.period <= max + (sz - min)
    }

    /// `[0, period]` with the full-period flag set.
    fn set_full(&mut self) {
        self.min = 0.0;
        self.max = self.period;
        self.full_period = true;
    }

    /// True when `value` lies in the extent, ends included, to the period's scaled
    /// zero (`ContainsValue`).
    #[must_use]
    pub fn contains_value(&self, value: f64) -> bool {
        // low work - Full Period, all points are in
        if self.is_full_period() {
            return true;
        }

        // low work - empty set, no points are in
        if self.is_empty() {
            return false;
        }

        let sz = self.period.scaled_zero();

        if (self.min - self.max).abs() < sz {
            // Pt Ivl
            return ((self.min - value).abs() < sz) || ((self.max - value).abs() < sz);
        }
        if self.min < self.max {
            // no seam Ivl
            (value > self.min - sz) && (value < self.max + sz)
        } else {
            // cross seam Ivl
            (value > self.min - sz) || (value < self.max + sz)
        }
    }

    /// Sets the interval to `[min, max]` (crossing the seam when `max < min`), with
    /// a new period when `period` is given (`SetMinMax`). When `min` and `max` agree to
    /// the scaled zero the extent becomes the point between them if `single_point`, its ends in
    /// order (`min()` is then the smaller of the two), else the full period.
    ///
    /// # Errors
    ///
    /// [`NumError::InvalidInput`] (`SM_ERR_INVALID_INPUT`) when `min` or `max` is
    /// outside `[0, period]`. As upstream, the extent is updated anyway.
    pub fn set_min_max(
        &mut self,
        min: f64,
        max: f64,
        period: Option<f64>,
        single_point: bool,
    ) -> Result<()> {
        // local
        let period = period.unwrap_or(self.period);

        // check input - bounds must be in range:[0 period]
        let bad = min < 0.0 || min > period || max < 0.0 || max > period;

        let sz = period.scaled_zero();

        self.period = period;

        if (max - min).abs() < sz {
            if single_point {
                // degen pt inv, its ends in order: the other way round they would be a span
                // that leaves out only what is between them (`add_interval`)
                (self.min, self.max) = if min > max { (max, min) } else { (min, max) };
                self.full_period = false;
            } else {
                // Full period inv
                self.set_full();
            }
        } else {
            self.min = min;
            self.max = max;
            self.full_period = (self.period - (self.max - self.min)) < sz;
        }

        if bad {
            return Err(NumError::InvalidInput {
                operation: "geom::periodic_extent1d::PeriodicExtent1d::set_min_max",
                reason: Invalid::OutsidePeriod,
            });
        }
        Ok(())
    }

    /// True when this extent lies inside `other` (equal extents contain each other;
    /// both should have the same period) (`IsContainedBy`).
    #[must_use]
    pub fn is_contained_by(&self, other: &Self) -> bool {
        let sz = self.period.scaled_zero();

        // low work - other is FullPeriod
        if other.is_full_period() {
            return true;
        }

        // low work - self is Empty (subset of every extent, including empty)
        if self.is_empty() {
            return true;
        }

        // low work - other is Empty (self is non-empty here)
        if other.is_empty() {
            return false;
        }

        // low work - a full period lies only inside another full period
        if self.is_full_period() {
            return false;
        }

        // when this Ivl Crosses Seam
        if self.crosses_seam() {
            // only a seam crossing Ivl can contain another seam crossing Ivl
            if !other.crosses_seam() {
                return false;
            }
            return (self.max < other.max + sz) && (self.min > other.min - sz);
        }

        if other.crosses_seam() {
            // both end points in one end or the other of the split other interval
            ((self.min < other.max + sz) && (self.max < other.max + sz))
                || ((self.min > other.min - sz) && (self.max > other.min - sz))
        } else {
            other.contains_value(self.min) && other.contains_value(self.max)
        }
    }

    /// True when the two extents do not meet; touching at a point is not disjoint
    /// (`AreDisjoint`).
    #[must_use]
    pub fn are_disjoint(&self, other: &Self) -> bool {
        // low work: this or other are FullPeriods
        if self.is_full_period() || other.is_full_period() {
            return false;
        }

        // low work: either interval is the NULL set
        if self.is_empty() || other.is_empty() {
            return true;
        }

        // low work: either interval contains a boundary of the other
        if other.contains_value(self.min)
            || other.contains_value(self.max)
            || self.contains_value(other.min)
            || self.contains_value(other.max)
        {
            return false;
        }

        // the ends of this are off the other: remains this embracing the other
        if other.is_contained_by(self) {
            return false;
        }

        true
    }

    /// Midpoint of the interval, accounting for the seam; `0` when empty (`GetMid`).
    #[must_use]
    pub fn mid(&self) -> f64 {
        // empty set
        if self.is_empty() {
            return 0.0;
        }

        let seam = if self.min > self.max {
            if (self.min + self.max) < self.period {
                self.period / 2.0 // in 2nd half of period
            } else {
                -self.period / 2.0 // in 1st half of period
            }
        } else {
            0.0
        };
        ((self.min + self.max) / 2.0) + seam
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pe(min: f64, max: f64) -> PeriodicExtent1d {
        PeriodicExtent1d::from_parts(min, max, 1.0, false)
    }

    fn empty(period: f64) -> PeriodicExtent1d {
        PeriodicExtent1d::from_parts(BIG_DOUBLE, -BIG_DOUBLE, period, false)
    }

    #[test]
    fn full_and_predicates() {
        let f = PeriodicExtent1d::full(360.0);
        assert!(f.is_full_period());
        assert_eq!((f.min(), f.max(), f.period()), (0.0, 360.0, 360.0));
        assert!(!f.is_empty());
        assert!(!f.crosses_seam());
        assert!(empty(1.0).is_empty());
        assert!(pe(0.8, 0.2).crosses_seam());
        let mut p = pe(0.2, 0.4);
        p.set_full_period(false);
        assert!(!p.is_full_period());
        p.set_full_period(true);
        assert!(p.is_full_period());
    }

    #[test]
    fn normalize() {
        let e = pe(0.2, 0.4);
        assert_eq!(e.normalize_value(-0.25), 0.75);
        assert_eq!(e.normalize_value(1.25), 0.25);
        assert_eq!(e.normalize_value(1e-13), 0.0);
        assert_eq!(e.map_value(1.0 - 1e-13), 1.0);
        assert_eq!(empty(1.0).normalize_value(0.5), 0.0);
    }

    #[test]
    fn complement_cases() {
        let mut e = empty(2.0);
        e.complement();
        assert_eq!(e, PeriodicExtent1d::full(2.0));
        e.complement();
        assert!(e.is_empty());
        let mut p = pe(0.3, 0.3);
        p.complement();
        assert!(p.is_full_period());
        let mut i = pe(0.2, 0.6);
        i.complement();
        assert_eq!((i.min(), i.max()), (0.6, 0.2));
    }

    #[test]
    fn contains() {
        assert!(pe(0.2, 0.6).contains_value(0.4));
        assert!(!pe(0.2, 0.6).contains_value(0.7));
        assert!(pe(0.8, 0.2).contains_value(0.9));
        assert!(pe(0.8, 0.2).contains_value(0.1));
        assert!(!pe(0.8, 0.2).contains_value(0.5));
        assert!(pe(0.5, 0.5).contains_value(0.5));
        assert!(!empty(1.0).contains_value(0.5));
    }

    #[test]
    fn add_interval_cases() {
        let mut e = pe(0.2, 0.4);
        e.add_interval(0.3, 0.6, true).unwrap();
        assert_eq!((e.min(), e.max()), (0.2, 0.6));
        // disjoint: error, unchanged
        let mut e = pe(0.2, 0.4);
        assert!(e.add_interval(0.6, 0.7, true).is_err());
        assert_eq!(e, pe(0.2, 0.4));
        // seam crossing
        let mut e = pe(0.2, 0.4);
        e.add_interval(0.9, 0.3, true).unwrap();
        assert_eq!((e.min(), e.max()), (0.9, 0.4));
        // case 2 mapped to 1, disjoint restores
        let mut e = pe(0.8, 0.1);
        assert!(e.add_interval(0.3, 0.5, true).is_err());
        assert_eq!(e, pe(0.8, 0.1));
        // out of range
        assert!(pe(0.2, 0.4).add_interval(1.5, 0.3, true).is_err());
        // full
        let mut e = pe(0.2, 0.4);
        e.add_interval(0.0, 1.0, true).unwrap();
        assert!(e.is_full_period());
        // an empty extent takes the interval (WR-6; upstream: the full period)
        let mut e = empty(1.0);
        e.add_interval(0.2, 0.3, true).unwrap();
        assert!(!e.is_full_period());
        assert_eq!((e.min(), e.max()), (0.2, 0.3));
    }

    /// Two spans across the seam that meet at their other ends cover the full circle. A gap
    /// between those ends stays.
    #[test]
    fn two_spans_across_the_seam_that_meet_are_the_full_period() {
        for (extent, from, to) in [
            (pe(0.5, 0.1), 0.9, 0.5),
            (pe(0.9, 0.5), 0.5, 0.1),
            (pe(0.5, 0.1), 0.9, 0.5 - 1e-13),
            (pe(0.5, 0.1), 0.9, 0.6),
        ] {
            let mut e = extent;
            e.add_interval(from, to, true).unwrap();
            assert_eq!(e, PeriodicExtent1d::full(1.0), "{extent:?} {from} {to}");
        }
        let mut e = pe(0.5, 0.1);
        e.add_interval(0.9, 0.4, true).unwrap();
        assert_eq!(e, pe(0.5, 0.4));
    }

    #[test]
    fn set_min_max_cases() {
        let mut e = pe(0.1, 0.2);
        e.set_min_max(0.5, 0.5, None, true).unwrap();
        assert_eq!(e, pe(0.5, 0.5));
        e.set_min_max(0.5, 0.5, Some(2.0), false).unwrap();
        assert_eq!(e, PeriodicExtent1d::full(2.0));
        let r = e.set_min_max(-0.5, 0.5, None, false);
        assert!(matches!(r, Err(NumError::InvalidInput { .. })));
        assert_eq!((e.min(), e.max()), (-0.5, 0.5));
    }

    #[test]
    fn containment_and_disjoint() {
        assert!(pe(0.3, 0.4).is_contained_by(&pe(0.2, 0.6)));
        assert!(!pe(0.3, 0.7).is_contained_by(&pe(0.2, 0.6)));
        assert!(pe(0.9, 0.1).is_contained_by(&pe(0.8, 0.2)));
        assert!(pe(0.85, 0.9).is_contained_by(&pe(0.8, 0.2)));
        assert!(!pe(0.8, 0.2).is_contained_by(&pe(0.1, 0.9)));
        assert!(pe(0.1, 0.2).are_disjoint(&pe(0.3, 0.4)));
        assert!(!pe(0.1, 0.3).are_disjoint(&pe(0.3, 0.4)));
        assert!(!pe(0.1, 0.9).are_disjoint(&pe(0.3, 0.4)));
        assert!(pe(0.1, 0.9).are_disjoint(&empty(1.0)));
    }

    #[test]
    fn mid_cases() {
        assert_eq!(pe(0.2, 0.6).mid(), 0.4);
        assert!((pe(0.8, 0.1).mid() - 0.95).abs() < 1e-15);
        assert!((pe(0.9, 0.2).mid() - 0.05).abs() < 1e-15);
        assert_eq!(empty(1.0).mid(), 0.0);
    }

    #[test]
    fn wr6_empty_add_interval_sets_exact_interval() {
        let mut e = empty(1.0);
        e.add_interval(0.2, 0.3, true).unwrap();
        assert!(!e.is_full_period());
        assert!(!e.is_empty());
        assert_eq!((e.min(), e.max()), (0.2, 0.3));

        e.add_interval(0.3, 0.6, true).unwrap();
        assert_eq!((e.min(), e.max()), (0.2, 0.6));
    }

    #[test]
    fn wr6_empty_add_interval_crossing_seam() {
        let mut e = empty(1.0);
        e.add_interval(0.8, 0.2, true).unwrap();
        assert!(!e.is_full_period());
        assert!(!e.is_empty());
        assert!(e.crosses_seam());
        assert_eq!((e.min(), e.max()), (0.8, 0.2));
    }

    #[test]
    fn wr6_empty_add_interval_backward() {
        let mut e = empty(1.0);
        e.add_interval(0.5, 0.2, false).unwrap();
        assert!(!e.is_full_period());
        assert!(!e.is_empty());
        assert_eq!((e.min(), e.max()), (0.2, 0.5));
    }

    #[test]
    fn wr6_empty_add_interval_full_period_span() {
        let mut e = empty(1.0);
        e.add_interval(0.0, 1.0, true).unwrap();
        assert!(e.is_full_period());
        assert_eq!((e.min(), e.max()), (0.0, 1.0));
    }

    #[test]
    fn seam_crossing_contains_both_endpoints_symmetrically() {
        let e = pe(0.8, 0.2);
        let sz = e.period().scaled_zero();
        assert!(e.contains_value(0.8));
        assert!(e.contains_value(0.2));
        assert!(e.contains_value(0.8 - 0.5 * sz));
        assert!(e.contains_value(0.2 + 0.5 * sz));
        assert!(!e.contains_value(0.8 - 2.0 * sz));
        assert!(!e.contains_value(0.2 + 2.0 * sz));
        // Touching at the seam-crossing extent's min is not disjoint.
        assert!(!e.are_disjoint(&pe(0.5, 0.8)));
    }

    #[test]
    fn span_only_add_interval_within_tol_below_min_does_not_collapse() {
        let sz = 1.0_f64.scaled_zero();
        // Case 1: non-crossing extent + crossing span touching `min` from below within `sz`.
        let mut e = pe(0.2, 0.6);
        e.add_interval(0.8, 0.2 - 0.5 * sz, true).unwrap();
        assert!(!e.is_full_period());
        assert_eq!(e, pe(0.8, 0.6));

        // Case 2 (swapped into SpanOnly): crossing extent + non-crossing span touching `max`
        // from above within `sz`.
        let mut e2 = pe(0.8, 0.2 - 0.5 * sz);
        e2.add_interval(0.2, 0.6, true).unwrap();
        assert!(!e2.is_full_period());
        assert_eq!(e2, pe(0.8, 0.6));
    }

    #[test]
    fn set_min_max_seam_point_is_not_full_period() {
        let mut e = pe(0.2, 0.4);
        e.set_min_max(1.0, 0.0, Some(1.0), true).unwrap();
        assert!(!e.is_full_period());
        assert_eq!((e.min(), e.max()), (1.0, 0.0));

        // Full span [0, period] still marks full_period = true.
        e.set_min_max(0.0, 1.0, Some(1.0), true).unwrap();
        assert!(e.is_full_period());
    }

    #[test]
    fn is_contained_by_handles_empty_and_full_consistently() {
        let emp = empty(1.0);
        let full = PeriodicExtent1d::full(1.0);
        let non_cross = pe(0.2, 0.8);
        let cross = pe(0.8, 0.2);
        let seam_pt = PeriodicExtent1d::from_parts(0.0, 1.0, 1.0, false);

        assert!(emp.is_contained_by(&full));
        assert!(emp.is_contained_by(&emp));
        assert!(emp.is_contained_by(&non_cross));
        assert!(emp.is_contained_by(&cross));

        assert!(!non_cross.is_contained_by(&emp));
        assert!(!cross.is_contained_by(&emp));
        assert!(!full.is_contained_by(&emp));
        assert!(!full.is_contained_by(&non_cross));
        assert!(!full.is_contained_by(&cross));
        assert!(!full.is_contained_by(&seam_pt));
        assert!(full.is_contained_by(&full));
    }

    #[test]
    fn span_only_exact_tolerance_boundary_preserves_full_coverage() {
        let sz = 1.0_f64.scaled_zero();
        // Exact boundary: from < self.max + sz and to == self.min - sz covers the full circle.
        let mut e = pe(0.2, 0.6);
        e.add_interval(0.2 - 0.5 * sz, 0.2 - sz, true).unwrap();
        assert_eq!(e, PeriodicExtent1d::full(1.0));
        assert!(e.contains_value(0.9));

        // Swapped operand order (case 2 mapped into SpanOnly).
        let mut e2 = pe(0.2 - 0.5 * sz, 0.2 - sz);
        e2.add_interval(0.2, 0.6, true).unwrap();
        assert_eq!(e2, PeriodicExtent1d::full(1.0));
        assert!(e2.contains_value(0.9));
    }

    #[test]
    fn complement_of_seam_point_is_full_period() {
        let mut e = pe(0.2, 0.4);
        e.set_min_max(1.0, 0.0, Some(1.0), true).unwrap();
        assert!(!e.is_full_period());
        e.complement();
        assert_eq!(e, PeriodicExtent1d::full(1.0));
    }

    #[test]
    fn neither_seam_case_reaching_full_period_sets_full_flag() {
        let mut e = pe(0.0, 0.5);
        e.add_interval(0.5, 1.0, true).unwrap();
        assert_eq!(e, PeriodicExtent1d::full(1.0));
    }

    #[test]
    fn add_interval_preserves_unflagged_seam_point_without_setting_full() {
        // Unflagged [0, period] is a seam point, not full coverage.
        let mut e = PeriodicExtent1d::from_parts(0.0, 1.0, 1.0, false);
        e.add_interval(0.0, 0.0, true).unwrap();
        assert!(!e.is_full_period());
        assert!(e.contains_value(0.0));
        assert!(e.contains_value(1.0));
        assert!(!e.contains_value(0.5));

        // Adding a crossing span over the seam stays non-full.
        let mut e2 = PeriodicExtent1d::from_parts(0.0, 1.0, 1.0, false);
        e2.add_interval(0.8, 0.2, true).unwrap();
        assert!(!e2.is_full_period());
        assert_eq!(e2, pe(0.8, 0.2));

        // Adding a disjoint interior span fails without mutating the seam point.
        let mut e3 = PeriodicExtent1d::from_parts(0.0, 1.0, 1.0, false);
        assert!(e3.add_interval(0.3, 0.6, true).is_err());
        assert!(!e3.is_full_period());
        assert_eq!((e3.min(), e3.max()), (0.0, 1.0));
    }
}
