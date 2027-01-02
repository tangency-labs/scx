// Moved from solidcore `solidcore/crates/solidcore/src/geom/extent3d.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: `source/SMLib/src/SmExtent3d.cpp`,
// `source/SMLib/inc/SmExtent3d.h`.
// Changes: `from_pseudo_box` and `circumscribe` stay in solidcore (they need `PseudoBox`);
// `min`/`max` fields private; errors are `NumError`; paths. `is_defined` (`AssertDefined`, the
// destructor's `SM_UNDEF_DOUBLE` sentinel) is gone (`docs/01-architecture.md` §10.1), so
// `intersect_line` no longer refuses a box holding that value; the test `predicates` drops its
// check.
// Then the inside-out empty extent went: an `Extent3d` is never inverted, and a fold is a
// `Hull3d`. `new`, `Default`, `init`, `is_init`, `has_negative_volume`, `add_point`,
// `set_unbounded` (now `UNBOUNDED`), the `set_*` setters and `BoundaryType::code` went:
// `from_bounds` and `from_corners` answer `Option`, the swapping constructor is `spanning`, an
// axis is replaced by `with_x_interval`.., and the expansions take and return the value. u/v/w
// are x/y/z. `intersect` answers `Option`.
// Then the ends became finite by construction (research 63 P0, D1): every constructor and
// transform refuses a non-finite end (`Option`); `UNBOUNDED`, `BoundaryType`,
// `boundary_types`, `is_bounded`, `any_bounds` and `approximate_unbounded*` went (a missing end
// is a `ParamDomain` variant, and its working extent carries WR-4's lesson), and so did the
// unbounded-marker branches of `intersect_line`'s slabs.
//! Axis-aligned 3D extents (bounding boxes): construction, growth, set operations,
//! distances, containment and classification predicates, and line clipping.
//!
//! Upstream: `source/SMLib/src/SmExtent3d.cpp`, `source/SMLib/inc/SmExtent3d.h`.
//!
//! | Rust                                   | Upstream                                       |
//! |----------------------------------------|------------------------------------------------|
//! | [`Extent3d`]                           | `SmExtent3d`                                   |
//! | [`Hull3d`]                             | `SmExtent3d()`, `Init`, `AddPoint3d`           |
//! | [`Extent3d::spanning`]                 | `SmExtent3d(const SmPoint3d&, const SmPoint3d&)` |
//! | [`Extent3d::from_point`]               | `SmExtent3d(const SmPoint3d&)`                 |
//! | [`Extent3d::from_bounds`]              | `SmExtent3d(double x6)`, `SetMinMax(double x6)` (`None` where it fails) |
//! | [`Extent3d::from_corners`]             | `SetMinMax(const SmPoint3d&, const SmPoint3d&)` (`None` where it fails) |
//! | [`Extent3d::from_intervals`]           | (the three intervals set)                      |
//! | [`Extent3d::min`], [`Extent3d::max`], [`Extent3d::mid`] | `GetMin()`, `GetMax()`, `GetMid()` |
//! | [`Extent3d::x_min`] .. [`Extent3d::z_max`] | `GetUMin` .. `GetWMax`                     |
//! | [`Extent3d::min_at`], [`Extent3d::max_at`] | `GetMin(ULONG)`, `GetMax(ULONG)`           |
//! | [`Extent3d::max_length`]               | `GetMaxLength`                                 |
//! | [`Extent3d::max_dimension`]            | `GetMaxDimension`                              |
//! | [`Extent3d::evaluate`]                 | `Evaluate`                                     |
//! | [`Extent3d::union`]                    | `Union`                                        |
//! | [`Extent3d::intersect`]                | `Intersect`                                    |
//! | [`Extent3d::max_distance_squared`]     | `MaximumDistanceSquared`                       |
//! | [`Extent3d::min_distance_squared`]     | `MinimumDistanceSquared`                       |
//! | [`Extent3d::max_distance`]             | `MaximumDistance`                              |
//! | [`Extent3d::min_distance`]             | `MinimumDistance`                              |
//! | [`Extent3d::expanded_relative`]        | `ExpandRelative`                               |
//! | [`Extent3d::expanded`], [`Extent3d::shrunk`] | `ExpandAbsolute`                         |
//! | [`Extent3d::size`]                     | `GetSize`                                      |
//! | [`Extent3d::corners`]                  | `GetCorners`                                   |
//! | [`Extent3d::edges`]                    | `GetEdges`                                     |
//! | [`Extent3d::planes`]                   | `GetPlanes`                                    |
//! | [`Extent3d::x_length`] .. [`Extent3d::z_length`] | `XLength`, `YLength`, `ZLength`      |
//! | [`Extent3d::sphere_bound`]             | `ComputeSphereBound`                           |
//! | [`Extent3d::distance_to_plane`]        | `DistanceToPlane`                              |
//! | [`Extent3d::cone_bound_to`]            | `ComputeConeBoundTo`                           |
//! | [`Extent3d::are_disjoint`]             | `AreDisjoint`                                  |
//! | [`Extent3d::is_contained_by`]          | `IsContainedBy`                                |
//! | [`Extent3d::is_point_sized`]           | `IsPointSized`                                 |
//! | [`Extent3d::contains_point`]           | `ContainsPoint3d`                              |
//! | [`Extent3d::contains_line_seg`]        | `ContainsLineSeg3d`                            |
//! | [`Extent3d::is_point_on_boundary`]     | `IsPoint3dOnBoundary`                          |
//! | [`Extent3d::intersect_line`], [`LineHit`] | `IntersectLine`                             |
//! | [`Extent3d::x_interval`], [`Extent3d::y_interval`], [`Extent3d::z_interval`] | `GetUInterval`, `GetVInterval`, `GetWInterval` |
//! | [`Extent3d::with_x_interval`], [`Extent3d::with_y_interval`], [`Extent3d::with_z_interval`] | `SetUInterval`, `SetVInterval`; with [`Extent1d::with_min`] and [`Extent1d::with_max`], `SetUMin`..`SetVMax` |
//! | [`Extent3d::grown`]                    | (not upstream) every side moved out, rounded outward |
//! | [`Extent3d::max_distance_to_point`]    | (not upstream) the farthest of the corners from a point |
//! | [`Extent3d::span_along`]               | (not upstream) the box's reach along a direction |
//! | [`Extent3d::meets_ray`]                | (not upstream) whether a forward ray meets the padded box |
//! | [`Extent3d::ray_entry`]                | (not upstream) how far along a forward ray it enters the padded box |
//!
//! Deviations:
//! - Out-params become return values ([`LineHit`], [`SphereBound`], tuples, arrays).
//!   `GetCorners`/`GetEdges`/`GetPlanes` return fixed-size arrays.
//! - `IntersectLine` leaves `rdTEnter`/`rdTExit` unset when nothing is found; the
//!   [`LineHit`] variants carry only the parameters upstream sets.
//! - `ComputeSphereBound`'s optional inner radius is always computed.
//! - Every end is finite, as [`Extent1d`]'s (research 63 D1). Upstream's
//!   `±SM_INFINITE_PARAMETER` markers, `SetUnbounded`, `IsBounded`, `AnyBounds`,
//!   `ApproximateUnbounded` and `SmBoundaryType` have no counterpart on the box: a missing end
//!   is a [`ParamDomain`](crate::domain::ParamDomain) variant, and its working extent keeps
//!   `ApproximateUnbounded`'s rule (WR-4). A constructor or transform whose end would be ±inf
//!   or NaN answers `None`, and `IntersectLine`'s slabs need no marker branch.
//! - Status codes: `SM_ERR_INVALID_INPUT` is [`NumError::InvalidInput`]; `Intersect`'s
//!   failure (an `Init()` result) is `None`; the `SM_ERR` of `ComputeConeBoundTo` is [`NumFailure`](crate::error::NumFailure) with code 1001.
//! - `SetUInterval`/`SetVInterval` only validate their argument under
//!   `SM_DEBUG_CODE`; in the release build they always succeed, so the Rust methods
//!   return the extent.
//! - No extent is inverted: a fold starts a [`Hull3d`] at ±inf (upstream ±1e20, so a
//!   coordinate beyond 1e20 now counts where upstream lost it), and an expansion by a
//!   negative amount is [`Extent3d::shrunk`], `None` where upstream left the box inverted.
//! - The destructor's "undefined" sentinel values have no Rust counterpart (a dropped
//!   value cannot be used), nor has `AssertDefined`.
//! - `SM_ASSERT*` debug checks are not ported (they do not change results).
//! - Upstream bug kept: `ContainsLineSeg3d` returns true when *either* end point is
//!   inside (it ORs the two tests). See `plan/findings.md`.
//! - `SmExtent3d(const SmPseudoBox&)` and `Circumscribe` (`from_pseudo_box`,
//!   `circumscribe` in solidcore) stay with the pseudo box, above this layer.

use crate::error::{Invalid, NumError, Result};
use crate::extent1d::{Extent1d, Hull1d};
use crate::interval::{Ivl, round_down, round_up};
use crate::math::{BIG_DOUBLE, EFF_ZERO, EFF_ZERO_SQ, PI, Point3, Vec3};
use crate::vector3d::{Axis, UnitVec3, asin, sqrt};

/// Result of [`Extent3d::intersect_line`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LineHit {
    /// No intersection (upstream count 0).
    Miss,
    /// The line grazes the box at one parameter (upstream count 1,
    /// `rdTEnter == rdTExit == t`).
    Touch {
        /// Line parameter of the touching point.
        t: f64,
    },
    /// A portion of the line is inside the box (upstream count 2).
    Through {
        /// Parameter where the line enters the box.
        enter: f64,
        /// Parameter where the line leaves the box.
        exit: f64,
    },
}

impl LineHit {
    /// Upstream `rlNumFound` (0, 1 or 2).
    #[must_use]
    pub const fn count(self) -> u32 {
        match self {
            Self::Miss => 0,
            Self::Touch { .. } => 1,
            Self::Through { .. } => 2,
        }
    }
}

/// Result of [`Extent3d::sphere_bound`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SphereBound {
    /// Centre of the extent (and of both spheres).
    pub center: Point3,
    /// Radius of the sphere that contains the whole extent.
    pub radius: f64,
    /// Radius of the largest centred sphere inside the extent (smallest half side).
    pub min_radius: f64,
}

/// An axis-aligned 3D box `[min, max]` (`SmExtent3d`), often a bounding box; never
/// inverted.
///
/// The invariant is `min <= max` on each axis with every end finite. A box that may be
/// absent is an `Option<Extent3d>`; a fold over points is a [`Hull3d`].
///
/// `PartialEq` compares the corner points exactly (not upstream `operator==`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Extent3d {
    min: Point3,
    max: Point3,
}

/// A running hull of points, for folds (`SmExtent3d()` then `AddPoint3d`): the three
/// [`Hull1d`]s of its axes, starting at ±inf so that [`Hull3d::add`] needs no branch.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Hull3d {
    x: Hull1d,
    y: Hull1d,
    z: Hull1d,
}

impl Hull3d {
    /// Nothing added.
    pub const EMPTY: Self = Self {
        x: Hull1d::EMPTY,
        y: Hull1d::EMPTY,
        z: Hull1d::EMPTY,
    };

    /// Grows the hull to cover `p` (`AddPoint3d`); a NaN coordinate is passed over.
    #[inline]
    pub fn add(&mut self, p: Point3) {
        self.x.add(p.x);
        self.y.add(p.y);
        self.z.add(p.z);
    }

    /// Grows the hull to cover the box `e`.
    #[inline]
    pub fn add_extent(&mut self, e: Extent3d) {
        self.x.add_extent(e.x_interval());
        self.y.add_extent(e.y_interval());
        self.z.add_extent(e.z_interval());
    }

    /// The hull of both.
    #[must_use]
    pub fn union(self, other: Self) -> Self {
        Self {
            x: self.x.union(other.x),
            y: self.y.union(other.y),
            z: self.z.union(other.z),
        }
    }

    /// The box covered, `None` when no point was added (or an axis has only NaN, or ±inf
    /// was added).
    #[must_use]
    pub fn finish(self) -> Option<Extent3d> {
        Some(Extent3d::from_intervals(
            self.x.finish()?,
            self.y.finish()?,
            self.z.finish()?,
        ))
    }
}

impl FromIterator<Point3> for Hull3d {
    fn from_iter<I: IntoIterator<Item = Point3>>(points: I) -> Self {
        let mut h = Self::EMPTY;
        for p in points {
            h.add(p);
        }
        h
    }
}

/// A large coordinate along another axis must not widen this face's tolerance.
fn in_slab(min: f64, max: f64, q: f64, roundoff: f64) -> bool {
    let tol = EFF_ZERO * (1.0 + q.abs()) + roundoff;
    q.is_finite() && q >= min - tol && q <= max + tol
}

/// The rounding in `q = p + t * v` for a `t` clipped on any axis, and more than that between two
/// such `t`, `p` and `q`, of one point.
fn roundoff(p: f64, q: f64) -> f64 {
    // The gap, division, midpoint, product and sum can each round.
    // Cancellation can leave q near zero even for a long step.
    // Bound the step by |p| + |q|, scaling before adding to avoid overflow.
    let g = crate::certified::gamma(5);
    g * p.abs() + g * q.abs()
}

/// The parameter where the coordinate `p + t * v` is at `end`.
fn crossing(end: f64, p: f64, v: f64) -> f64 {
    let gap = end - p;
    if gap.is_finite() {
        gap / v
    } else {
        // The difference can overflow even though the quotient fits.
        ((0.5 * end - 0.5 * p) / v) * 2.0
    }
}

/// `IntersectLine`'s slab parameters `(tmin, tmax)` along one axis, `None` where the line runs
/// along the slab and outside of it. `largest` is the direction's largest component, `size` the
/// box's largest side, and `over` the parameter where the line passes the box's middle along that
/// component: the line drifts across the slab by `|v| size / largest` at most while it is over the
/// box. Where that is within the zero, the line runs along the slab, and its coordinate over the box
/// is tested here, independent of how far the line runs along another axis. Any other component
/// clips, however small, as a wide box can be crossed on it.
fn slab(min: f64, max: f64, p: f64, v: f64, [largest, size, over]: [f64; 3]) -> Option<(f64, f64)> {
    let along = EFF_ZERO * largest;
    if v == 0.0 || v.abs() <= along && v.abs() * size <= along {
        let (at, off) = if v == 0.0 {
            (p, 0.0)
        } else {
            let at = p + v * over;
            (at, roundoff(p, at))
        };
        return in_slab(min, max, at, off).then_some((f64::NEG_INFINITY, f64::INFINITY));
    }
    let (near, far) = if v > 0.0 { (min, max) } else { (max, min) };
    Some((crossing(near, p, v), crossing(far, p, v)))
}

impl Extent3d {
    /// The box spanned by two corner points; coordinates are swapped per axis so
    /// that `min <= max`, `None` when a coordinate is not finite (`SmExtent3d(rMin, rMax)`).
    #[must_use]
    #[inline]
    pub fn spanning(a: Point3, b: Point3) -> Option<Self> {
        // `&`, not `&&`: every check runs, so the test compiles without a branch per axis.
        let finite = a.x.is_finite()
            & a.y.is_finite()
            & a.z.is_finite()
            & b.x.is_finite()
            & b.y.is_finite()
            & b.z.is_finite();
        // Sorted after the test, on purpose: sorted before it, the compiler branched on each
        // `a > b` (mispredicted half the time on mixed corners), 7.0 ns a call against 3.1
        // (one E-core, i9-13900); after it, each sort is a branch-free select.
        let sorted = |a: f64, b: f64| if a > b { (b, a) } else { (a, b) };
        let ((x0, x1), (y0, y1), (z0, z1)) = (sorted(a.x, b.x), sorted(a.y, b.y), sorted(a.z, b.z));
        finite.then_some(Self {
            min: Point3::new(x0, y0, z0),
            max: Point3::new(x1, y1, z1),
        })
    }

    /// The point-sized box at `p`, `None` when a coordinate is not finite
    /// (`SmExtent3d(rMinAndMax)`).
    #[must_use]
    pub const fn from_point(p: Point3) -> Option<Self> {
        if p.x.is_finite() && p.y.is_finite() && p.z.is_finite() {
            Some(Self { min: p, max: p })
        } else {
            None
        }
    }

    /// The box with corners `min` and `max`, `None` when `min > max` on an axis or a
    /// coordinate is not finite (`SetMinMax(rMin, rMax)`, which refuses the inverted pair).
    #[must_use]
    pub fn from_corners(min: Point3, max: Point3) -> Option<Self> {
        Some(Self::from_intervals(
            Extent1d::new(min.x, max.x)?,
            Extent1d::new(min.y, max.y)?,
            Extent1d::new(min.z, max.z)?,
        ))
    }

    /// The box with the given bounds, `None` when one is inverted or not finite
    /// (`SmExtent3d(UMin, VMin, WMin, UMax, VMax, WMax)`, `SetMinMax(double x6)`).
    #[must_use]
    pub fn from_bounds(
        x_min: f64,
        y_min: f64,
        z_min: f64,
        x_max: f64,
        y_max: f64,
        z_max: f64,
    ) -> Option<Self> {
        Self::from_corners(
            Point3::new(x_min, y_min, z_min),
            Point3::new(x_max, y_max, z_max),
        )
    }

    /// The box `x × y × z`.
    #[must_use]
    pub const fn from_intervals(x: Extent1d, y: Extent1d, z: Extent1d) -> Self {
        Self {
            min: Point3::new(x.min(), y.min(), z.min()),
            max: Point3::new(x.max(), y.max(), z.max()),
        }
    }

    /// The smallest box covering `points`, `None` for none (a [`Hull3d`] fold).
    ///
    /// A returned box doesn't show that every point was finite: a NaN hides behind another point.
    #[must_use]
    pub fn hull<I: IntoIterator<Item = Point3>>(points: I) -> Option<Self> {
        points.into_iter().collect::<Hull3d>().finish()
    }

    /// Minimum corner (`GetMin()`).
    #[must_use]
    pub const fn min(&self) -> Point3 {
        self.min
    }

    /// Maximum corner (`GetMax()`).
    #[must_use]
    pub const fn max(&self) -> Point3 {
        self.max
    }

    /// Centre, `(max + min) / 2` (`GetMid()`).
    #[must_use]
    pub fn mid(&self) -> Point3 {
        self.max.midpoint(self.min)
    }

    /// Lower bound for the Euclidean distance from a finite point.
    /// A single separating axis suffices. Round each gap down so a strict
    /// comparison against an upper bound preserves equal-distance ties.
    #[must_use]
    pub fn separation_lower(&self, p: Point3) -> f64 {
        let gap = |x: f64, lo: f64, hi: f64| (lo - x).max(x - hi).next_down();
        0_f64
            .max(gap(p.x, self.min.x, self.max.x))
            .max(gap(p.y, self.min.y, self.max.y))
            .max(gap(p.z, self.min.z, self.max.z))
    }

    /// Outward-rounded radius about a given centre enclosing the entire box.
    /// The centre need not be inside. Infinity is a valid upper bound when
    /// no finite radius can be established.
    #[must_use]
    pub fn radius_upper(&self, center: Point3) -> f64 {
        use crate::interval::{Ivl, norm3_upper};
        let reach = |a: f64, b: f64, c: f64| Ivl::new(a, b).sub_ulp(Ivl::from(c)).mag();
        norm3_upper([
            reach(self.min.x, self.max.x, center.x),
            reach(self.min.y, self.max.y, center.y),
            reach(self.min.z, self.max.z, center.z),
        ])
    }

    /// Minimum x (`GetUMin`).
    #[must_use]
    pub const fn x_min(&self) -> f64 {
        self.min.x
    }

    /// Maximum x (`GetUMax`).
    #[must_use]
    pub const fn x_max(&self) -> f64 {
        self.max.x
    }

    /// Minimum y (`GetVMin`).
    #[must_use]
    pub const fn y_min(&self) -> f64 {
        self.min.y
    }

    /// Maximum y (`GetVMax`).
    #[must_use]
    pub const fn y_max(&self) -> f64 {
        self.max.y
    }

    /// Minimum z (`GetWMin`).
    #[must_use]
    pub const fn z_min(&self) -> f64 {
        self.min.z
    }

    /// Maximum z (`GetWMax`).
    #[must_use]
    pub const fn z_max(&self) -> f64 {
        self.max.z
    }

    /// Minimum along `axis` (`GetMin(ULONG)`, which answered 0.0 past 2).
    #[must_use]
    pub fn min_at(&self, axis: Axis) -> f64 {
        self.min[axis]
    }

    /// Maximum along `axis` (`GetMax(ULONG)`).
    #[must_use]
    pub fn max_at(&self, axis: Axis) -> f64 {
        self.max[axis]
    }

    /// Largest side length (`GetMaxLength`).
    #[must_use]
    pub fn max_length(&self) -> f64 {
        self.x_length().max(self.y_length()).max(self.z_length())
    }

    /// The x interval (`GetUInterval`).
    #[must_use]
    pub const fn x_interval(&self) -> Extent1d {
        Extent1d::from_ordered(self.min.x, self.max.x)
    }

    /// The y interval (`GetVInterval`).
    #[must_use]
    pub const fn y_interval(&self) -> Extent1d {
        Extent1d::from_ordered(self.min.y, self.max.y)
    }

    /// The z interval (`GetWInterval`).
    #[must_use]
    pub const fn z_interval(&self) -> Extent1d {
        Extent1d::from_ordered(self.min.z, self.max.z)
    }

    /// This box with its x interval `ivl` (`SetUInterval`).
    #[must_use]
    pub const fn with_x_interval(self, ivl: Extent1d) -> Self {
        Self::from_intervals(ivl, self.y_interval(), self.z_interval())
    }

    /// This box with its y interval `ivl` (`SetVInterval`).
    #[must_use]
    pub const fn with_y_interval(self, ivl: Extent1d) -> Self {
        Self::from_intervals(self.x_interval(), ivl, self.z_interval())
    }

    /// This box with its z interval `ivl` (not upstream, which sets only U and V).
    #[must_use]
    pub const fn with_z_interval(self, ivl: Extent1d) -> Self {
        Self::from_intervals(self.x_interval(), self.y_interval(), ivl)
    }

    /// Largest absolute coordinate of either corner, a NaN one skipped (`GetMaxDimension`).
    #[must_use]
    pub fn max_dimension(&self) -> f64 {
        let (x, y, z) = (self.x_interval(), self.y_interval(), self.z_interval());
        x.max_dimension()
            .max(y.max_dimension())
            .max(z.max_dimension())
    }

    /// The point at normalised coordinates `(nx, ny, nz)`: `0` gives the minimum, `1`
    /// the maximum (exactly), values outside `[0, 1]` extrapolate (`Evaluate`).
    #[must_use]
    pub fn evaluate(&self, nx: f64, ny: f64, nz: f64) -> Point3 {
        Point3::new(
            self.x_interval().evaluate(nx),
            self.y_interval().evaluate(ny),
            self.z_interval().evaluate(nz),
        )
    }

    /// The smallest box containing both boxes (`Union`).
    ///
    /// Each end is `f64::min`/`f64::max` of the two, so `min(0.0, -0.0)` may give either
    /// zero; no result reads the sign of a zero end.
    #[must_use]
    pub fn union(self, other: Self) -> Self {
        Self {
            min: Point3::new(
                self.min.x.min(other.min.x),
                self.min.y.min(other.min.y),
                self.min.z.min(other.min.z),
            ),
            max: Point3::new(
                self.max.x.max(other.max.x),
                self.max.y.max(other.max.y),
                self.max.z.max(other.max.z),
            ),
        }
    }

    /// The overlap of two boxes, `None` when they are disjoint (`Intersect`).
    #[must_use]
    pub fn intersect(self, other: Self) -> Option<Self> {
        if self.are_disjoint(&other, 0.0) {
            return None;
        }
        Some(Self {
            min: Point3::new(
                self.min.x.max(other.min.x),
                self.min.y.max(other.min.y),
                self.min.z.max(other.min.z),
            ),
            max: Point3::new(
                self.max.x.min(other.max.x),
                self.max.y.min(other.max.y),
                self.max.z.min(other.max.z),
            ),
        })
    }

    /// Squared diagonal of the union: an upper bound, to rounding, on the squared distance
    /// between two points of the two boxes (`MaximumDistanceSquared`).
    #[must_use]
    #[inline]
    pub fn max_distance_squared(&self, other: &Self) -> f64 {
        let u = self.union(*other);
        (u.max - u.min).length_squared()
    }

    /// Smallest squared distance between a point of each box; `0` when they touch
    /// or overlap (`MinimumDistanceSquared`).
    #[must_use]
    #[inline]
    pub fn min_distance_squared(&self, other: &Self) -> f64 {
        // the gap on one axis, as selects rather than branches: the boxes are ordered, so
        // at most one of the two differences is positive, and a positive one is the gap
        let gap = |lo: f64, hi: f64, other_lo: f64, other_hi: f64| {
            let below = other_lo - hi;
            let above = lo - other_hi;
            let below = if below > 0.0 { below } else { 0.0 };
            let above = if above > 0.0 { above } else { 0.0 };
            above + below
        };
        let (a, b) = (self, other);
        Vec3::new(
            gap(a.min.x, a.max.x, b.min.x, b.max.x),
            gap(a.min.y, a.max.y, b.min.y, b.max.y),
            gap(a.min.z, a.max.z, b.min.z, b.max.z),
        )
        .length_squared()
    }

    /// Square root of [`Extent3d::max_distance_squared`] (`MaximumDistance`).
    #[must_use]
    pub fn max_distance(&self, other: &Self) -> f64 {
        sqrt(self.max_distance_squared(other))
    }

    /// (not upstream) The largest distance from `p` to a point of the box: the distance to
    /// the farthest of its eight corners, which on each axis is the bound farther from `p`.
    #[must_use]
    pub fn max_distance_to_point(&self, p: Point3) -> f64 {
        let far = |lo: f64, hi: f64, x: f64| {
            if (x - lo).abs() >= (hi - x).abs() {
                x - lo
            } else {
                hi - x
            }
        };
        Vec3::new(
            far(self.min.x, self.max.x, p.x),
            far(self.min.y, self.max.y, p.y),
            far(self.min.z, self.max.z, p.z),
        )
        .length()
    }

    /// (not upstream) The distance from `p` to the nearest point of the box: 0 in it or on its
    /// sides. NaN for a point with a NaN coordinate, wherever its other coordinates lie.
    #[must_use]
    pub fn min_distance_to_point(&self, p: Point3) -> f64 {
        let out = |lo: f64, hi: f64, x: f64| x - x.clamp(lo, hi);
        Vec3::new(
            out(self.min.x, self.max.x, p.x),
            out(self.min.y, self.max.y, p.y),
            out(self.min.z, self.max.z, p.z),
        )
        .length()
    }

    /// (not upstream) How far the box reaches from `origin` along `direction`, `[low, high]`:
    /// the least and the greatest [`Vec3::distance_along`] of its points, as many lengths as
    /// `direction` is long. Those are corners; on each axis the bound farther along `direction`
    /// adds to `high` and the other to `low`.
    #[must_use]
    pub fn span_along(&self, origin: Point3, direction: Vec3) -> [f64; 2] {
        let (mut low, mut high) = (0.0, 0.0);
        for axis in Axis::ALL {
            let d = direction[axis];
            let ends = [
                (self.min_at(axis) - origin[axis]) * d,
                (self.max_at(axis) - origin[axis]) * d,
            ];
            low += ends[0].min(ends[1]);
            high += ends[0].max(ends[1]);
        }
        [low, high]
    }

    /// Square root of [`Extent3d::min_distance_squared`] (`MinimumDistance`).
    #[must_use]
    pub fn min_distance(&self, other: &Self) -> f64 {
        sqrt(self.min_distance_squared(other))
    }

    /// Every side moved outwards by `factor` times the box size on that axis
    /// (`ExpandRelative` with `factor >= 0`; below zero or NaN leaves the box), `None` when
    /// an end would not be finite.
    #[must_use]
    pub fn expanded_relative(self, factor: f64) -> Option<Self> {
        Some(Self::from_intervals(
            self.x_interval().expanded_relative(factor)?,
            self.y_interval().expanded_relative(factor)?,
            self.z_interval().expanded_relative(factor)?,
        ))
    }

    /// Every side moved outwards by `d` (`ExpandAbsolute` with `d >= 0`), `None` when an
    /// end would not be finite. A `d` below zero or NaN leaves the box: shrinking is
    /// [`Extent3d::shrunk`].
    #[must_use]
    pub fn expanded(self, d: f64) -> Option<Self> {
        Some(Self::from_intervals(
            self.x_interval().expanded(d)?,
            self.y_interval().expanded(d)?,
            self.z_interval().expanded(d)?,
        ))
    }

    /// (not upstream) Every side moved outwards by `d`, at least 0, and rounded outward, so the
    /// box holds every point within `d` of this one on each axis. [`Extent3d::expanded`] rounds
    /// to nearest and can fall short of that. Every end is rounded, so the box is a little
    /// larger for a `d` of 0 too.
    ///
    /// `None` when an end would not be finite, a NaN `d` included. A `d` below zero moves the
    /// sides inwards, `None` where that inverts an axis.
    #[must_use]
    #[inline]
    pub fn grown(self, d: f64) -> Option<Self> {
        let down = |x: f64| round_down(x - d);
        let up = |x: f64| round_up(x + d);
        Self::from_bounds(
            down(self.min.x),
            down(self.min.y),
            down(self.min.z),
            up(self.max.x),
            up(self.max.y),
            up(self.max.z),
        )
    }

    /// Every side moved inwards by `d` (`ExpandAbsolute(-d)`), `None` when that inverts an
    /// axis or an end is not finite.
    #[must_use]
    pub fn shrunk(self, d: f64) -> Option<Self> {
        Some(Self::from_intervals(
            self.x_interval().shrunk(d)?,
            self.y_interval().shrunk(d)?,
            self.z_interval().shrunk(d)?,
        ))
    }

    /// The diagonal vector `max - min` (`GetSize`).
    #[must_use]
    pub fn size(&self) -> Vec3 {
        Vec3::new(
            self.max.x - self.min.x,
            self.max.y - self.min.y,
            self.max.z - self.min.z,
        )
    }

    /// The eight corners in upstream's fixed order
    /// `000 010 100 110 001 011 101 111` (digits are x, y, z) (`GetCorners`).
    #[must_use]
    pub fn corners(&self) -> [Point3; 8] {
        [
            self.evaluate(0.0, 0.0, 0.0),
            self.evaluate(0.0, 1.0, 0.0),
            self.evaluate(1.0, 0.0, 0.0),
            self.evaluate(1.0, 1.0, 0.0),
            self.evaluate(0.0, 0.0, 1.0),
            self.evaluate(0.0, 1.0, 1.0),
            self.evaluate(1.0, 0.0, 1.0),
            self.evaluate(1.0, 1.0, 1.0),
        ]
    }

    /// The twelve edges as 24 end points; points `2k` and `2k+1` bound edge `k`
    /// (`GetEdges`; upstream order).
    #[must_use]
    pub fn edges(&self) -> [Point3; 24] {
        const N: [[f64; 3]; 24] = [
            // x == 0 plane
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
            [0.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
            // x == 1 plane
            [1.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [1.0, 1.0, 1.0],
            [1.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            // edges from x == 0 to x == 1
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
        ];
        N.map(|[x, y, z]| self.evaluate(x, y, z))
    }

    /// A point and inward normal for each of the six bounding planes: the min
    /// corner with `+x, +y, +z`, then the max corner with `-x, -y, -z` (`GetPlanes`).
    #[must_use]
    pub fn planes(&self) -> ([Point3; 6], [Vec3; 6]) {
        (
            [self.min, self.min, self.min, self.max, self.max, self.max],
            [
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(-1.0, 0.0, 0.0),
                Vec3::new(0.0, -1.0, 0.0),
                Vec3::new(0.0, 0.0, -1.0),
            ],
        )
    }

    /// `max.x - min.x` (`XLength`).
    #[must_use]
    pub fn x_length(&self) -> f64 {
        self.max.x - self.min.x
    }

    /// `max.y - min.y` (`YLength`).
    #[must_use]
    pub fn y_length(&self) -> f64 {
        self.max.y - self.min.y
    }

    /// `max.z - min.z` (`ZLength`).
    #[must_use]
    pub fn z_length(&self) -> f64 {
        self.max.z - self.min.z
    }

    /// The signed distance along the unit `plane_unit_normal` from the plane through
    /// `plane_point` to the nearest corner of the box, `0` when corners lie on both
    /// sides of (or in) the plane (`DistanceToPlane`).
    #[must_use]
    pub fn distance_to_plane(&self, plane_point: Point3, plane_unit_normal: Vec3) -> f64 {
        let mut min_dist = BIG_DOUBLE;
        let mut x = self.min.x;
        for _ in 0..2 {
            let mut y = self.min.y;
            for _ in 0..2 {
                let mut z = self.min.z;
                for _ in 0..2 {
                    let this_pt = Point3::new(x, y, z);
                    let this_dist = plane_unit_normal.dot(this_pt - plane_point);
                    if min_dist < BIG_DOUBLE - 1.0 && this_dist * min_dist <= 0.0 {
                        return 0.0; // opposite sides of (or in) plane
                    }
                    if this_dist.abs() < min_dist.abs() {
                        min_dist = this_dist;
                    }
                    z = self.max.z;
                }
                y = self.max.y;
            }
            x = self.max.x;
        }
        min_dist
    }

    /// Centre and radii of the enclosing and the inscribed centred spheres
    /// (`ComputeSphereBound`).
    #[must_use]
    pub fn sphere_bound(&self) -> SphereBound {
        let center = self.evaluate(0.5, 0.5, 0.5);
        let corner = self.evaluate(1.0, 1.0, 1.0);
        let radius = corner.distance(center);
        let dx = (center.x - corner.x).abs();
        let dy = (center.y - corner.y).abs();
        let dz = (center.z - corner.z).abs();
        let d = dx.min(dy);
        SphereBound {
            center,
            radius,
            min_radius: d.min(dz),
        }
    }

    /// The cone of directions from points of `self` to points of `other`: an axis
    /// and a half angle in radians (`ComputeConeBoundTo`).
    ///
    /// When the boxes overlap (the centre of `self` lies in the bounding sphere of
    /// the grown `other`) the angle is `PI` and the axis is the unit vector between
    /// the centres (or `+z` if they coincide); otherwise the axis is the
    /// (non-unit) vector between the centres.
    pub fn cone_bound_to(&self, other: &Self) -> Result<(Vec3, f64)> {
        let size = self.size();
        let half = Vec3::new(size.x / 2.0, size.y / 2.0, size.z / 2.0);
        let temp = Self {
            min: other.min - half,
            max: other.max + half,
        };
        let sphere = temp.sphere_bound();
        let (sph_cent, sph_rad) = (sphere.center, sphere.radius);
        let this_cent = self.evaluate(0.5, 0.5, 0.5);
        let vec = sph_cent - this_cent;
        let dist = vec.length();
        let scale = 1.0 + sph_cent.max_dimension();
        if dist < sph_rad + EFF_ZERO * scale {
            // A squared length against a squared length (EC2b): the pin compares it with
            // `EFF_ZERO * scale`, a length, which reads every centre offset under
            // `1e-6 sqrt(scale)` as none. `Unitize` fails only below EFF_ZERO_SQ, which this
            // test excludes (`scale >= 1`; a NaN fails it): upstream's SM_ERR exit is
            // unreachable and not ported, and the non-failing unitize gives the same vector.
            let axis = if vec.length_squared() > EFF_ZERO_SQ * scale * scale {
                vec.normalized().map_or(Vec3::Z, UnitVec3::as_vec)
            } else {
                Vec3::new(0.0, 0.0, 1.0)
            };
            Ok((axis, PI))
        } else {
            Ok((vec, asin(sph_rad / dist)))
        }
    }

    /// True when the boxes are separated by more than `tol` on some axis
    /// (`AreDisjoint`).
    #[must_use]
    pub fn are_disjoint(&self, other: &Self, tol: f64) -> bool {
        self.min.x > other.max.x + tol
            || self.min.y > other.max.y + tol
            || self.min.z > other.max.z + tol
            || self.max.x < other.min.x - tol
            || self.max.y < other.min.y - tol
            || self.max.z < other.min.z - tol
    }

    /// True when `self` lies inside `other` grown by `tol` (`IsContainedBy`).
    #[must_use]
    pub fn is_contained_by(&self, other: &Self, tol: f64) -> bool {
        !(self.min.x < other.min.x - tol
            || self.min.y < other.min.y - tol
            || self.min.z < other.min.z - tol
            || self.max.x > other.max.x + tol
            || self.max.y > other.max.y + tol
            || self.max.z > other.max.z + tol)
    }

    /// True when no side is longer than `tol` (`IsPointSized`; upstream's default
    /// `tol` is `EFF_ZERO`).
    #[must_use]
    pub fn is_point_sized(&self, tol: f64) -> bool {
        !((self.max.x - self.min.x).abs() > tol
            || (self.max.y - self.min.y).abs() > tol
            || (self.max.z - self.min.z).abs() > tol)
    }

    /// True when `p` lies inside the box grown by `tol` (`ContainsPoint3d`).
    #[must_use]
    pub fn contains_point(&self, p: Point3, tol: f64) -> bool {
        !(p.x < self.min.x - tol
            || p.y < self.min.y - tol
            || p.z < self.min.z - tol
            || p.x > self.max.x + tol
            || p.y > self.max.y + tol
            || p.z > self.max.z + tol)
    }

    /// Upstream `ContainsLineSeg3d`: true when **either** end point is in the box
    /// grown by `tol` (upstream ORs the two point tests although its comment says
    /// both; kept for fidelity).
    #[must_use]
    pub fn contains_line_seg(&self, start: Point3, end: Point3, tol: f64) -> bool {
        let a = self.contains_point(start, tol);
        let b = self.contains_point(end, tol);
        a | b
    }

    /// Whether `p` is within `tol` of a side, and the inward "binormal" `(du, dv, dw)`
    /// with `+1` near a min side, `-1` near a max side (min checked first), `0`
    /// otherwise (`IsPoint3dOnBoundary`; upstream's default `tol` is `EFF_ZERO`).
    #[must_use]
    pub fn is_point_on_boundary(&self, p: Point3, tol: f64) -> (bool, Vec3) {
        let mut on = false;
        let axis = |pc: f64, lo: f64, hi: f64, on: &mut bool| {
            if (pc - lo).abs() <= tol {
                *on = true;
                1.0
            } else if (pc - hi).abs() <= tol {
                *on = true;
                -1.0
            } else {
                0.0
            }
        };
        let du = axis(p.x, self.min.x, self.max.x, &mut on);
        let dv = axis(p.y, self.min.y, self.max.y, &mut on);
        let dw = axis(p.z, self.min.z, self.max.z, &mut on);
        (on, Vec3::new(du, dv, dw))
    }

    /// Clips the line `point + t * dir` against the box (`IntersectLine`).
    /// The returned parameters count in units of the original `dir`.
    /// Parallel faces and grazing points use the same tolerance on each axis,
    /// `EFF_ZERO * (1 + |coordinate|)`, plus rounding in reconstructing that
    /// coordinate. Translating along a face cannot widen it.
    ///
    /// Fails when `dir` is shorter than `EFF_ZERO`, when `point` or `dir` is not
    /// finite, or when a hit parameter overflows in the caller's units.
    pub fn intersect_line(&self, point: Point3, dir: Vec3) -> Result<LineHit> {
        const OP: &str = "geom::extent3d::Extent3d::intersect_line";
        let line = [point.x, point.y, point.z, dir.x, dir.y, dir.z];
        if !line.iter().all(|c| c.is_finite()) || dir.length_squared() < EFF_ZERO_SQ {
            return Err(NumError::invalid_input(OP, Invalid::UndefinedLine));
        }
        // A power of two preserves the ratios at a point contact. Keep the
        // original units if scaling down would round a tiny component.
        let mut scale = crate::dense::unit_scale(dir.max_dimension());
        // A displacement can be as large as twice f64::MAX. In that case
        // keep the dominant component at least two so its parameters fit.
        if !(point.max_dimension() + self.max_dimension()).is_finite() {
            scale *= 2.0;
        }
        let scaled = dir * scale;
        let (dir, scale) = if scale < 1.0 && scaled / scale != dir {
            (dir, 1.0)
        } else {
            (scaled, scale)
        };
        let largest = dir.max_dimension();
        let (middle, from, along) = if dir.x.abs() == largest {
            (self.min.x.midpoint(self.max.x), point.x, dir.x)
        } else if dir.y.abs() == largest {
            (self.min.y.midpoint(self.max.y), point.y, dir.y)
        } else {
            (self.min.z.midpoint(self.max.z), point.z, dir.z)
        };
        let over = [
            largest,
            self.size().max_dimension(),
            crossing(middle, from, along),
        ];
        let [
            Some((tmin_x, tmax_x)),
            Some((tmin_y, tmax_y)),
            Some((tmin_z, tmax_z)),
        ] = [
            slab(self.min.x, self.max.x, point.x, dir.x, over),
            slab(self.min.y, self.max.y, point.y, dir.y, over),
            slab(self.min.z, self.max.z, point.z, dir.z, over),
        ]
        else {
            return Ok(LineHit::Miss);
        };
        let d_min = tmin_z.max(tmin_x).max(tmin_y);
        let d_max = tmax_z.min(tmax_x).min(tmax_y);
        let parameter = |t: f64| {
            let value = t * scale;
            value
                .is_finite()
                .then_some(value)
                .ok_or(NumError::invalid_input(OP, Invalid::Overflows))
        };

        // Upstream note [B70]: in an extreme grazing case the midpoint can be far
        // from the box although the line passes within tolerance, so the ends are
        // checked too when the midpoint is outside.
        let middle = d_min.midpoint(d_max);
        let inside = |t: f64| {
            let inside_axis = |min: f64, max: f64, p: f64, v: f64| {
                let step = t * v;
                let q = if step.is_finite() {
                    p + step
                } else {
                    // Opposite signs can bring an overflowing product back into range.
                    crate::eft::fma(t, v, p)
                };
                in_slab(min, max, q, roundoff(p, q))
            };
            t.is_finite()
                && inside_axis(self.min.x, self.max.x, point.x, dir.x)
                && inside_axis(self.min.y, self.max.y, point.y, dir.y)
                && inside_axis(self.min.z, self.max.z, point.z, dir.z)
        };
        if inside(middle) {
            // Measure the graze in the box's units along the dominant axis.
            // The parameters of one far point can cross by their own rounding.
            let gap = d_min - d_max;
            if gap.abs() * dir.max_dimension() < EFF_ZERO
                || gap >= 0.0 && gap <= roundoff(d_min, d_max)
            {
                // Average so the interval is exactly degenerate and never inverted.
                return Ok(LineHit::Touch {
                    t: parameter(middle)?,
                });
            }
            if d_min < d_max {
                return Ok(LineHit::Through {
                    enter: parameter(d_min)?,
                    exit: parameter(d_max)?,
                });
            }
            return Ok(LineHit::Miss);
        }
        if inside(d_min) {
            return Ok(LineHit::Touch {
                t: parameter(d_min)?,
            });
        }
        if inside(d_max) {
            return Ok(LineHit::Touch {
                t: parameter(d_max)?,
            });
        }
        Ok(LineHit::Miss)
    }

    /// (not upstream) Whether the forward ray `origin + t * dir` (`t >= 0`) meets this finite box
    /// inflated for its diagonal, `tolerance` and coordinate rounding: whether
    /// [`Extent3d::ray_entry`] finds an entry.
    ///
    /// Conservative on non-finite inputs: returns `true` when `origin`, `dir`, or the padded
    /// bounds are non-finite or when any slab endpoint is `NaN`, so callers using this for
    /// culling never skip a box prematurely.
    #[must_use]
    pub fn meets_ray(&self, origin: Point3, dir: Vec3, tolerance: f64) -> bool {
        self.ray_entry(origin, dir, tolerance).is_some()
    }

    /// (not upstream) Whether the forward ray `origin + t * dir` (`t >= 0`) can reach this box as
    /// it stands, no margin added: each slab's crossing is rounded one ulp outward
    /// ([`Ivl::sub_ulp`], [`Ivl::div_ulp`]), so `false` is a proof that the ray misses, and a ray
    /// that misses by more than those roundings is refused, however small the box. It is what a
    /// test of a small triangle asks first, whose own signs cancel far from it; to cull
    /// boxes over a loose shape take [`Extent3d::meets_ray`].
    ///
    /// `true` where `origin` or `dir` is not finite.
    #[must_use]
    pub fn can_meet_ray(&self, origin: Point3, dir: Vec3) -> bool {
        if !origin.is_finite() || !dir.is_finite() {
            return true;
        }
        self.ray_start(origin, dir).is_some()
    }

    /// Lower bound on the first non-negative ray parameter, for finite inputs.
    /// Round the differences and quotients outwards even for a padded box:
    /// far from the origin their rounding alone may exceed the padding.
    fn ray_start(&self, origin: Point3, dir: Vec3) -> Option<f64> {
        let (mut t_lo, mut t_hi) = (0.0_f64, f64::INFINITY);
        for (oo, dd, min, max) in [
            (origin.x, dir.x, self.min.x, self.max.x),
            (origin.y, dir.y, self.min.y, self.max.y),
            (origin.z, dir.z, self.min.z, self.max.z),
        ] {
            // Compare before subtraction: opposite, finite coordinates may
            // have an infinite difference and leave the interval unbounded.
            if (dd > 0.0 && max < oo) || (dd < 0.0 && min > oo) {
                return None;
            }
            if dd == 0.0 {
                if oo < min || oo > max {
                    return None;
                }
                continue;
            }
            let t = Ivl::new(min, max).sub_ulp(oo.into()).div_ulp(dd.into());
            t_lo = t_lo.max(t.lo);
            t_hi = t_hi.min(t.hi);
            if t_lo > t_hi {
                return None;
            }
        }
        Some(t_lo)
    }

    /// (not upstream) Where the forward ray `origin + t * dir` (`t >= 0`) first enters this box
    /// inflated as [`Extent3d::meets_ray`] inflates it: its distance from `origin` along the
    /// ray (`t |dir|`, a length in the box's units whatever the length of `dir`), `0` when
    /// `origin` is inside; `None` exactly when [`Extent3d::meets_ray`] is `false`. A point of
    /// the unpadded box that the ray reaches lies at least the padding farther along it, so no
    /// hit on what the box bounds is nearer than this: a caller fires at boxes nearest entry
    /// first and stops at a box that starts beyond its nearest hit (the pin's, #21693).
    ///
    /// Conservative as [`Extent3d::meets_ray`] is: `Some(0.0)` where it answers `true` without
    /// clipping (inputs or padded bounds not finite, a slab endpoint `NaN`), and where the
    /// distance does not come out finite.
    #[must_use]
    pub fn ray_entry(&self, origin: Point3, dir: Vec3, tolerance: f64) -> Option<f64> {
        if !origin.is_finite() || !dir.is_finite() {
            return Some(0.0);
        }
        let tol_pad = if tolerance.is_finite() && tolerance > 0.0 {
            tolerance * 10.0
        } else {
            0.0
        };
        let pad = (self.size().length() * 1e-6).max(tol_pad).max(1e-4);
        if !pad.is_finite() {
            return Some(0.0);
        }
        // A pad smaller than half a coordinate ulp can disappear entirely.
        let lo = self.min.map(|x| (x - pad).next_down());
        let hi = self.max.map(|x| (x + pad).next_up());
        if !lo.is_finite() || !hi.is_finite() {
            return Some(0.0);
        }
        let t_lo = Self { min: lo, max: hi }.ray_start(origin, dir)?;
        // The square of a direction shorter than about 1e-154 is below the range. A power of two
        // leaves every other length as it is, to the bit.
        let scale = crate::dense::unit_scale(dir.max_dimension());
        let along = t_lo / scale * (dir * scale).length();
        Some(if along.is_finite() { along } else { 0.0 })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_base::hash::Rng;

    fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    fn bx(x_min: f64, y_min: f64, z_min: f64, x_max: f64, y_max: f64, z_max: f64) -> Extent3d {
        Extent3d::from_bounds(x_min, y_min, z_min, x_max, y_max, z_max).unwrap()
    }

    /// The farthest point of a box from a point is its farthest corner, from inside, from
    /// outside and from a corner itself.
    #[test]
    fn separation_rounds_down_including_overflow() {
        let b = Extent3d::spanning(p(-1., 0., 2.), p(3., 5., 4.)).unwrap();
        assert_eq!(b.separation_lower(p(0., 0., 3.)), 0.);
        assert_eq!(b.separation_lower(p(6., -4., 4.)), 4_f64.next_down());
        let far = Extent3d::from_point(p(f64::MAX, 0., 0.)).unwrap();
        assert_eq!(far.separation_lower(p(-f64::MAX, 0., 0.)), f64::MAX);
    }

    #[test]
    fn the_largest_distance_to_a_point_is_to_the_farthest_corner() {
        let e = Extent3d::spanning(p(-1.0, 0.0, 2.0), p(3.0, 5.0, 4.0)).unwrap();
        for at in [
            p(0.0, 1.0, 3.0),
            p(10.0, -2.0, 0.0),
            p(-1.0, 0.0, 2.0),
            p(1.0, 2.5, 3.0),
        ] {
            let want = e
                .corners()
                .iter()
                .map(|c| (*c - at).length())
                .fold(0.0, f64::max);
            assert!((e.max_distance_to_point(at) - want).abs() < 1e-12, "{at:?}");
        }
        assert!((e.max_distance_to_point(p(-1.0, 0.0, 2.0)) - e.max_distance(&e)).abs() < 1e-12);
    }

    /// Boxes with sides on every sign, a flat one, one of a single point, and random ones from
    /// small to past the range where a side's length overflows.
    fn sample_boxes() -> Vec<Extent3d> {
        let most = f64::MAX;
        let mut boxes = vec![
            bx(-1.0, 0.0, 2.0, 3.0, 5.0, 4.0),
            bx(0.1, -0.2, -0.3, 0.7, 1.9, 2.3),
            bx(-2.0, 1.0, 3.0, 2.0, 1.0, 4.0),
            bx(0.3, 0.4, 0.5, 0.3, 0.4, 0.5),
            bx(-most, -most, -most, most, most, most),
        ];
        let mut rng = Rng::new(20);
        for i in 0..200 {
            let size = [1e-300, 1e-6, 1.0, 1e6, 1e300][i % 5];
            let mut at = || {
                p(
                    size * rng.next_signed_unit(),
                    size * rng.next_signed_unit(),
                    size * rng.next_signed_unit(),
                )
            };
            boxes.push(Extent3d::spanning(at(), at()).unwrap());
        }
        boxes
    }

    /// The box grown by `d` holds the exact ends `min - d` and `max + d`, also where the sum
    /// rounds inwards, and is larger than the box for a `d` of 0. No double lies between an exact
    /// end and its rounded one, so a grown end past the rounded one is past both.
    #[test]
    fn a_grown_box_holds_its_exact_ends() {
        use crate::eft::two_sum;

        let mut inexact = 0;
        for e in sample_boxes() {
            for d in [0.0, 5e-324, 1e-300, 1e-17, 1e-6, 0.1, 1.0, 1e6, 1e300] {
                let Some(g) = e.grown(d) else {
                    // Only the largest box has no room to grow.
                    assert_eq!(e.x_max(), f64::MAX, "{e:?} {d}");
                    continue;
                };
                for axis in Axis::ALL {
                    let (lo, lo_off) = two_sum(e.min_at(axis), -d);
                    let (hi, hi_off) = two_sum(e.max_at(axis), d);
                    let past = g.min_at(axis) < lo && hi < g.max_at(axis);
                    assert!(past, "{e:?} {d}: {g:?}");
                    inexact += usize::from(lo_off < 0.0) + usize::from(hi_off > 0.0);
                }
            }
        }
        assert!(inexact > 100, "{inexact}");
    }

    /// Bit for bit `round_down(min - d)` and `round_up(max + d)`, and no box exactly where one
    /// of those is not finite or an axis is inverted.
    #[test]
    fn a_grown_box_is_none_for_an_end_that_is_none() {
        let inf = f64::INFINITY;
        let out = [0.0, 5e-324, 1e-300, 1e-9, 0.1, 1.0, 1e300, f64::MAX, inf];
        let by: Vec<f64> = (out.iter().flat_map(|&d| [d, -d]))
            .chain([f64::NAN])
            .collect();
        let (mut some, mut none) = (0, 0);
        for e in sample_boxes() {
            for &d in &by {
                let lo = e.min().to_array().map(|x| round_down(x - d));
                let hi = e.max().to_array().map(|x| round_up(x + d));
                let ends = |(a, b): (&f64, &f64)| a.is_finite() && b.is_finite() && a <= b;
                let fits = lo.iter().zip(&hi).all(ends);
                let got = e.grown(d);
                assert_eq!(got.is_some(), fits, "{e:?} {d}");
                let Some(g) = got else {
                    none += 1;
                    continue;
                };
                some += 1;
                assert_eq!(g.min().to_array().map(f64::to_bits), lo.map(f64::to_bits));
                assert_eq!(g.max().to_array().map(f64::to_bits), hi.map(f64::to_bits));
            }
        }
        assert!(some > 1000 && none > 500, "{some} {none}");
        let e = bx(0.0, 0.0, 0.0, 1.0, 1.0, 1.0);
        for d in [inf, -inf, f64::NAN, -0.6] {
            assert_eq!(e.grown(d), None, "{d}");
        }
        assert!(e.grown(-0.4).is_some());
    }

    /// Each corner takes the box's own bound on every axis, to the bit, in the documented order:
    /// from the least corner to the greatest.
    #[test]
    fn the_corners_are_the_bounds_in_the_documented_order() {
        for e in sample_boxes() {
            let corners = e.corners();
            let digits = [
                [0, 0, 0],
                [0, 1, 0],
                [1, 0, 0],
                [1, 1, 0],
                [0, 0, 1],
                [0, 1, 1],
                [1, 0, 1],
                [1, 1, 1],
            ];
            for (corner, [x, y, z]) in corners.iter().zip(digits) {
                let want = [
                    [e.x_min(), e.x_max()][x],
                    [e.y_min(), e.y_max()][y],
                    [e.z_min(), e.z_max()][z],
                ];
                assert_eq!(
                    corner.to_array().map(f64::to_bits),
                    want.map(f64::to_bits),
                    "{e:?}"
                );
            }
            assert_eq!((corners[0], corners[7]), (e.min(), e.max()));
        }
    }

    /// The box of a box's corners is the box, and it holds each of them, flat or not.
    #[test]
    fn the_corners_span_their_box() {
        for e in sample_boxes() {
            assert_eq!(Extent3d::hull(e.corners()), Some(e));
            for corner in e.corners() {
                assert!(e.contains_point(corner, 0.0), "{corner:?} {e:?}");
                assert_eq!(e.min_distance_to_point(corner), 0.0);
            }
        }
    }

    /// The nearest point of a box lies on a side, an edge or a corner as the point is past one,
    /// two or three axes, on either side of each.
    #[test]
    fn the_least_distance_to_a_point_is_to_the_nearest_side_edge_or_corner() {
        let e = bx(-1.0, 0.0, 2.0, 3.0, 5.0, 4.0);
        // past an axis by 0, 2, 3 or 6 mm: 2, 3, 6 has the length 7
        let past = |lo: f64, hi: f64, d: f64| [(lo - d, d), (0.5 * (lo + hi), 0.0), (hi + d, d)];
        for (x, dx) in past(-1.0, 3.0, 2.0) {
            for (y, dy) in past(0.0, 5.0, 3.0) {
                for (z, dz) in past(2.0, 4.0, 6.0) {
                    let want = v(dx, dy, dz).length();
                    assert_eq!(e.min_distance_to_point(p(x, y, z)), want, "{x} {y} {z}");
                }
            }
        }
        assert_eq!(e.min_distance_to_point(p(5.0, 8.0, 10.0)), 7.0);
        // on a side, and one bit past it
        assert_eq!(e.min_distance_to_point(p(3.0, 1.0, 3.0)), 0.0);
        let next = 3.0_f64.next_up();
        assert_eq!(e.min_distance_to_point(p(next, 1.0, 3.0)), next - 3.0);
    }

    /// Against the definition at random points: no point of the box is nearer, one is that near,
    /// it is 0 just where the box holds the point, and no farther than the farthest corner.
    #[test]
    fn no_point_of_the_box_is_nearer_than_the_least_distance() {
        let mut rng = Rng::new(21);
        let e = bx(-1.0, 0.0, 2.0, 3.0, 5.0, 4.0);
        for _ in 0..2000 {
            let at = p(
                8.0 * rng.next_signed_unit(),
                8.0 * rng.next_signed_unit(),
                8.0 * rng.next_signed_unit(),
            );
            let least = e.min_distance_to_point(at);
            assert_eq!(least == 0.0, e.contains_point(at, 0.0), "{at:?}");
            assert!(least <= e.max_distance_to_point(at));
            let nearest = p(
                at.x.clamp(-1.0, 3.0),
                at.y.clamp(0.0, 5.0),
                at.z.clamp(2.0, 4.0),
            );
            assert!((least - (at - nearest).length()).abs() < 1e-14, "{at:?}");
            for _ in 0..20 {
                let q = e.evaluate(rng.next_f64(), rng.next_f64(), rng.next_f64());
                assert!(least <= (at - q).length() + 1e-14, "{at:?} {q:?}");
            }
        }
    }

    /// A coordinate that is not a number gives no distance, wherever the others lie. An endless
    /// one, or a distance past `f64::MAX`, is infinite.
    #[test]
    fn the_least_distance_to_a_point_that_is_not_finite() {
        let e = bx(-1.0, 0.0, 2.0, 3.0, 5.0, 4.0);
        for turn in 0..3 {
            let at = |c: f64, others: f64| {
                let mut a = [c, others, others];
                a.rotate_right(turn);
                Point3::from_array(a)
            };
            for others in [2.5, 100.0] {
                assert!(e.min_distance_to_point(at(f64::NAN, others)).is_nan());
                for c in [f64::INFINITY, f64::NEG_INFINITY] {
                    assert_eq!(e.min_distance_to_point(at(c, others)), f64::INFINITY);
                }
            }
        }
        let far = Extent3d::from_point(p(f64::MAX, 0.0, 0.0)).unwrap();
        let other_way = p(-f64::MAX, 0.0, 0.0);
        assert_eq!(far.min_distance_to_point(other_way), f64::INFINITY);
    }

    /// A box's reach along a direction runs from its lowest corner to its highest, each axis
    /// taking the bound on its side, along an axis, a slanted direction, one pointing back, a
    /// longer one and from an origin inside the box.
    #[test]
    fn the_span_along_a_direction_runs_from_the_lowest_corner_to_the_highest() {
        let e = Extent3d::spanning(p(-1.0, 0.0, 2.0), p(3.0, 5.0, 4.0)).unwrap();
        for (origin, direction, want) in [
            (p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), [2.0, 4.0]),
            (p(0.0, 0.0, 0.0), v(0.6, 0.0, -0.8), [-3.8, 0.2]),
            (p(1.0, 1.0, 1.0), v(-1.0, 0.0, 0.0), [-2.0, 2.0]),
            (p(1.0, 1.0, 1.0), v(1.0, 2.0, 2.0), [-2.0, 16.0]),
        ] {
            let got = e.span_along(origin, direction);
            let corners = e.corners().map(|c| c.distance_along(origin, direction));
            let lowest = corners.iter().copied().fold(f64::INFINITY, f64::min);
            let highest = corners.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            for (a, b) in [
                (got[0], want[0]),
                (got[1], want[1]),
                (lowest, want[0]),
                (highest, want[1]),
            ] {
                assert!((a - b).abs() < 1e-12, "{direction:?}: {got:?} vs {want:?}");
            }
        }
    }

    /// upstream `my_test_extent3d` (`tests/prog_test/src/smCurveTest.cpp`).
    #[test]
    fn upstream_my_test_extent3d() {
        let (v1, v2) = (p(1.0, 1.0, 1.0), p(2.0, 2.0, 1.0));
        let e1 = Extent3d::spanning(v1, v2).unwrap();
        assert_eq!(e1.min(), v1);
        assert_eq!(Extent3d::from_point(v2).unwrap().max(), v2);
        assert_eq!(Hull3d::EMPTY.finish(), None);
        let (v3, v4, v5) = (p(6.0, 6.0, 6.0), p(5.0, 5.0, 5.0), p(7.0, 7.0, 7.0));
        let e4 = Extent3d::hull([v3, v4, v5]).unwrap();
        assert_eq!((e4.min(), e4.max()), (v4, v5));
        let e5 = Extent3d::from_corners(v4, v5).unwrap();
        let e6 = Extent3d::spanning(p(-7.0, -7.0, -7.0), p(-5.0, -5.0, -5.0)).unwrap();
        assert!(e5.are_disjoint(&e6, 0.0));
        let u = e5.union(e6);
        assert_eq!((u.min(), u.max()), (p(-7.0, -7.0, -7.0), v5));
        let e7 = Extent3d::spanning(v4, v5).unwrap();
        assert_eq!(e4.intersect(e7), Some(e7));
        assert_eq!(e5.intersect(e6), None);
    }

    #[test]
    fn swap_and_replaced_intervals() {
        let e = Extent3d::spanning(p(3.0, -1.0, 2.0), p(1.0, 4.0, -2.0)).unwrap();
        assert_eq!(e.min(), p(1.0, -1.0, -2.0));
        assert_eq!(e.max(), p(3.0, 4.0, 2.0));
        assert_eq!(
            Extent3d::from_corners(p(1.0, 0.0, 0.0), p(0.0, 1.0, 1.0)),
            None
        );
        assert_eq!(e.x_interval().with_min(5.0), None);
        let x = e.x_interval().with_max(10.0).and_then(|i| i.with_min(5.0));
        let f = e.with_x_interval(x.unwrap());
        assert_eq!(f.y_interval().with_max(-3.0), None);
        let f = f.with_y_interval(f.y_interval().with_min(4.0).unwrap());
        assert_eq!(f.min(), p(5.0, 4.0, -2.0));
        assert_eq!(f.min_at(Axis::Y), 4.0);
        assert_eq!(f.max_at(Axis::Z), 2.0);
    }

    #[test]
    fn evaluate_exact_ends_and_corners() {
        let e = Extent3d::spanning(p(0.1, 0.2, 0.3), p(0.7, 1.9, 2.3)).unwrap();
        assert_eq!(e.evaluate(1.0, 1.0, 1.0), e.max());
        assert_eq!(e.corners()[3], p(0.7, 1.9, 0.3));
        let edges = e.edges();
        assert_eq!(edges[23], p(0.7, 1.9, 0.3));
        let (pts, nrm) = e.planes();
        assert_eq!((pts[4], nrm[4]), (e.max(), v(0.0, -1.0, 0.0)));
    }

    #[test]
    fn outward_radius_uses_the_actual_center() {
        let a = crate::fmath::powi(2., 52);
        let cell = bx(a, 0., 0., a + 1., 0., 0.);
        // The mathematical midpoint is not representable.
        let r = cell.radius_upper(p(a, 0., 0.));
        assert!((1.0..1.000000000001).contains(&r));
        assert!(cell.radius_upper(p(a - 2., 4., 0.)) >= 5.);
    }

    #[test]
    fn distances() {
        let a = Extent3d::spanning(p(0.0, 0.0, 0.0), p(1.0, 1.0, 1.0)).unwrap();
        let b = Extent3d::spanning(p(4.0, 5.0, 1.0), p(6.0, 6.0, 2.0)).unwrap();
        assert_eq!(a.min_distance_squared(&b), 9.0 + 16.0);
        assert_eq!(a.min_distance(&b), 5.0);
        assert_eq!(a.max_distance_squared(&b), 36.0 + 36.0 + 4.0);
        assert_eq!(a.min_distance(&a), 0.0);
    }

    #[test]
    fn a_line_is_clipped_in_units_of_the_given_direction() {
        let e = bx(0.0, 0.0, 0.0, 1.0, 1.0, 1.0);
        let start = p(-1.0, -1.0, 0.5);
        for s in [
            9e-13,
            EFF_ZERO.next_down(),
            EFF_ZERO,
            EFF_ZERO.next_up(),
            1.0,
            1e155,
        ] {
            let d = v(s, s, 0.0);
            assert_eq!(
                e.intersect_line(start, d).unwrap(),
                LineHit::Through {
                    enter: 1.0 / s,
                    exit: 2.0 / s
                }
            );
            assert_eq!(
                e.intersect_line(start, -d).unwrap(),
                LineHit::Through {
                    enter: -2.0 / s,
                    exit: -1.0 / s
                }
            );
            assert_eq!(
                e.intersect_line(p(-1.0, 1.0, 0.5), v(s, -s, 0.0)).unwrap(),
                LineHit::Touch { t: 1.0 / s }
            );
            assert_eq!(
                e.intersect_line(p(-1.0, -1.0, 2.0), d).unwrap(),
                LineHit::Miss
            );
        }
        let from = p(-1.0, 0.5, 0.5);
        assert!(
            e.intersect_line(from, Vec3::X * EFF_ZERO.next_down())
                .is_err()
        );
        assert_eq!(
            e.intersect_line(from, Vec3::X * EFF_ZERO).unwrap(),
            LineHit::Through {
                enter: 1.0 / EFF_ZERO,
                exit: 2.0 / EFF_ZERO
            }
        );
    }

    #[test]
    fn line_scaling_keeps_point_contacts_and_shallow_crossings() {
        let point = Extent3d::from_point(Point3::ORIGIN).unwrap();
        let d = v(100_000.0, 4_900_000.0, 0.0);
        assert_eq!(
            point.intersect_line(Point3::ORIGIN - d, d).unwrap(),
            LineHit::Touch { t: 1.0 }
        );
        let b = bx(-1e13, 0.0, 0.0, 1e13, 0.1, 1.0);
        let start = p(0.0, 0.75, 0.5);
        for s in [0.5, 1.0, 2.0] {
            assert_eq!(
                b.intersect_line(start, v(1e13 * s, s, 0.0)).unwrap(),
                LineHit::Through {
                    enter: -0.75 / s,
                    exit: -0.65 / s
                }
            );
        }
    }

    /// A line in the plane of a flat box, but for a rounding of its place and its direction, passes
    /// through it from side to side: it does not touch it at one place, past an end or not.
    #[test]
    fn a_line_along_a_flat_box_to_a_rounding_passes_through_it() {
        let flat = bx(0.0, 0.0, 5.0, 10.0, 4.0, 5.0);
        for tilt in [0.0, 1e-16, -3e-14, 9e-14] {
            for off in [0.0, 6e-13, -6e-13] {
                for s in [1.0, 1e-3, 250.0] {
                    let hit = flat.intersect_line(p(-2.0, 1.0, 5.0 + off), v(s, 0.0, tilt * s));
                    let Ok(LineHit::Through { enter, exit }) = hit else {
                        panic!("{tilt} {off} {s}: {hit:?}");
                    };
                    assert!((enter * s - 2.0).abs() < 1e-12 && (exit * s - 12.0).abs() < 1e-12);
                }
            }
        }
    }

    /// A point is met by a line through it from any distance and at any speed, though the
    /// parameters of its three coordinates differ by their rounding.
    #[test]
    fn a_far_point_on_a_line_is_met() {
        let mut met = 0;
        for far in [1.0, 3e4, 7e5, 1.1e9, 1.3e200] {
            for speed in [1.0, 117.0, -1e3] {
                for way in [
                    [1.0, 1.0 / 3.0, 0.1],
                    [0.7, -1.0, 1.0 / 7.0],
                    [0.3, 0.9, -1.0],
                ] {
                    let [x, y, z] = way.map(|w| w * far);
                    let b = Extent3d::from_point(Point3::ORIGIN).unwrap();
                    let hit = b.intersect_line(p(-x, -y, -z), v(x, y, z) * (speed / far));
                    let Ok(LineHit::Touch { t }) = hit else {
                        panic!("{far} {speed} {way:?}: {hit:?}");
                    };
                    assert!((t * speed / far - 1.0).abs() < 1e-14);
                    met += 1;
                }
            }
        }
        assert_eq!(met, 45);
        // a line past the point by more than the rounding
        let b = Extent3d::from_point(Point3::ORIGIN).unwrap();
        let past = b.intersect_line(p(-7e5, -7e5 + 1e-8, 0.0), v(1.0, 1.0, 0.0));
        assert_eq!(past.unwrap(), LineHit::Miss);
    }

    /// A ray without a direction is its origin: it meets the box where that is in the padded box, and
    /// enters it at 0.
    #[test]
    fn a_ray_of_no_direction_is_its_origin() {
        let b = bx(0.0, 0.0, 0.0, 1.0, 2.0, 3.0);
        for zero in [Vec3::ZERO, -Vec3::ZERO] {
            for on in [
                p(0.5, 1.0, 1.5),
                p(0.0, 0.0, 0.0),
                p(1.0, 2.0, 3.0),
                p(1.00005, 1.0, 1.0),
            ] {
                assert_eq!(b.ray_entry(on, zero, 0.0), Some(0.0), "{on:?}");
                assert!(b.meets_ray(on, zero, 0.0), "{on:?}");
            }
            for off in [p(1.001, 1.0, 1.0), p(0.5, -0.001, 1.0), p(0.5, 1.0, 1e300)] {
                assert_eq!(b.ray_entry(off, zero, 0.0), None, "{off:?}");
                assert!(!b.meets_ray(off, zero, 0.0), "{off:?}");
                assert!(!b.can_meet_ray(off, zero), "{off:?}");
            }
            assert!(b.can_meet_ray(p(1.0, 2.0, 3.0), zero));
        }
    }

    /// The length of a tiny direction is not lost: a box is never entered past the ray's first
    /// point in it, whatever the direction's length.
    #[test]
    fn a_ray_enters_no_later_for_a_tiny_direction() {
        let b = bx(3e9, 4e9, -1.0, 3e9 + 1.0, 4e9 + 1.0, 1.0);
        let at = |s: f64| b.ray_entry(Point3::ORIGIN, v(3.0 * s, 4.0 * s, 0.0), 0.0);
        let entry = at(1.0).unwrap();
        assert!(entry <= 5e9 && entry > 5e9 - 0.01, "{entry}");
        for power in [-960, -600, -540, -530, 500, 960] {
            let half = f64::from_bits(((1023 + power / 2) as u64) << 52);
            assert_eq!(at(half * half), Some(entry), "2^{power}");
        }
    }

    #[test]
    fn a_distant_midpoint_cannot_turn_a_miss_into_a_graze() {
        let b = bx(0.0, 0.0, 0.0, 1.0, 1.0, 1.0);
        for slope in [1e-13, 1e-310] {
            let dir = v(1.0, slope, 0.0);
            for d in [dir, -dir] {
                assert_eq!(
                    b.intersect_line(p(-1.0, 2.0, 0.5), d).unwrap(),
                    LineHit::Miss
                );
            }
        }
    }

    #[test]
    fn a_point_hit_survives_rounding_only_on_the_axis_that_cancelled() {
        let b = Extent3d::from_point(p(1.0, 0.0, 0.0)).unwrap();
        let start = p(0.0, -10_000.0, 0.0);
        // At speed 117 the rounded parameter and product leave y about 1.82e-12.
        for speed in [1.0, 117.0, -117.0, 234.0] {
            let dir = v(speed, speed * 10_000.0, 0.0);
            assert_eq!(
                b.intersect_line(start, dir).unwrap(),
                LineHit::Touch { t: 1.0 / speed }
            );
        }
        // The small z miss must not inherit the rounding of the long y step.
        assert_eq!(
            b.intersect_line(start, v(117.0, 1_170_000.0, 4e-10))
                .unwrap(),
            LineHit::Miss
        );
        assert_eq!(
            b.intersect_line(p(0.0, -10_000.0 + 1e-7, 0.0), v(117.0, 1_170_000.0, 0.0))
                .unwrap(),
            LineHit::Miss
        );
    }

    #[test]
    fn a_finite_line_hit_survives_an_overflowing_gap_and_step() {
        let b = bx(1e308, 0.0, 0.0, 1.1e308, 1.0, 1.0);
        let start = p(-1e308, 0.5, 0.5);
        // With speed four, even the parameter for a unit direction would overflow.
        for (speed, enter, exit) in [(1e308, 2.0, 2.1), (4.0, 5e307, 5.25e307)] {
            let d = v(speed, 0.0, 0.0);
            assert_eq!(
                b.intersect_line(start, d).unwrap(),
                LineHit::Through { enter, exit }
            );
            assert_eq!(
                b.intersect_line(start, -d).unwrap(),
                LineHit::Through {
                    enter: -exit,
                    exit: -enter
                }
            );
        }
        let end = Extent3d::from_point(p(1e308, 0.5, 0.5)).unwrap();
        assert_eq!(
            end.intersect_line(start, v(1e308, 0.0, 0.0)).unwrap(),
            LineHit::Touch { t: 2.0 }
        );
        assert!(matches!(
            b.intersect_line(start, Vec3::X),
            Err(NumError::InvalidInput {
                reason: Invalid::Overflows,
                ..
            })
        ));
    }

    #[test]
    fn parallel_and_shallow_lines_use_the_same_face_tolerance() {
        let shifted = bx(1e6, 0.0, 0.0, 1e6 + 1.0, 1.0, 1.0);
        for slope in [0.0, 1e-30, -1e-30] {
            let d = v(1.0, slope, 0.0);
            for y in [1.0 + 1e-7, -1e-7] {
                assert_eq!(
                    shifted.intersect_line(p(999_999.0, y, 0.5), d).unwrap(),
                    LineHit::Miss
                );
            }
            // Both paths still admit a graze within the y face's own tolerance.
            assert_ne!(
                shifted
                    .intersect_line(p(999_999.0, 1.0 + 1e-13, 0.5), d)
                    .unwrap(),
                LineHit::Miss
            );
        }
        let b = bx(0.0, 0.0, 0.0, 1e308, 1.0, 1.0);
        for d in [Vec3::X, -Vec3::X, v(1e308, 0.0, 0.0)] {
            // The far end overflows in the first case and is finite in the second.
            for x in [-1e308, 0.0] {
                assert_eq!(b.intersect_line(p(x, 5.0, 0.5), d).unwrap(), LineHit::Miss);
            }
        }
        let unit = bx(0.0, 0.0, 0.0, 1.0, 1.0, 1.0);
        assert_eq!(
            unit.intersect_line(p(-1.0, 1.0 + 1e-13, 0.5), Vec3::X)
                .unwrap(),
            LineHit::Through {
                enter: 1.0,
                exit: 2.0
            }
        );
    }

    #[test]
    fn a_finite_box_behind_the_ray_is_out_even_if_the_difference_overflows() {
        for x in [-1e308, 1e308] {
            let b = Extent3d::from_point(p(-x, 0.0, 0.0)).unwrap();
            let o = p(x, 0.0, 0.0);
            let d = Vec3::X * x.signum();
            assert!(!b.can_meet_ray(o, d));
            assert!(!b.meets_ray(o, d, 0.0));
            assert_eq!(b.ray_entry(o, d, 0.0), None);
        }
    }

    #[test]
    fn coordinate_rounding_cannot_hide_a_point_on_the_ray() {
        // The two points are exact multiples of (3, 7, 0), by 37/2^20 and
        // 549755813906. The old slab bounds missed by one parameter ulp.
        let d = v(3.0, 7.0, 0.0);
        let o = Point3::ORIGIN + d * (37.0 / 1_048_576.0);
        let far = p(1_649_267_441_718.0, 3_848_290_697_342.0, 0.0);
        for s in [0.5, 1.0, 2.0] {
            let point = far.map(|x| x * s);
            let b = Extent3d::from_point(point).unwrap();
            assert!(b.can_meet_ray(o, d));
            assert!(b.meets_ray(o, d, 0.0));
            let entry = b.ray_entry(o, d, 0.0).unwrap();
            let distance = (point - o).length();
            assert!(entry <= distance && entry >= distance - 8.0 * f64::EPSILON * distance);
            assert_eq!(b.ray_entry(o, -d, 0.0), None);
            assert!(!b.meets_ray(o + Vec3::Z, d, 0.0));
        }
        // Just below 2^40 the upper pad rounds up, just above it rounds away.
        let edge = f64::from_bits((1023 + 40) << 52);
        for z in [edge.next_down(), edge, edge.next_up()] {
            let b = Extent3d::from_point(p(0.0, 0.0, z)).unwrap();
            let origin = |h| p(-1.0, 0.0, h);
            assert!(b.meets_ray(origin(z), Vec3::X, 0.0));
            let upper = (z + 1e-4).next_up();
            assert!(b.meets_ray(origin(upper), Vec3::X, 0.0));
            assert!(!b.meets_ray(origin(upper.next_up()), Vec3::X, 0.0));
        }
    }

    #[test]
    fn line_intersections() {
        let e = Extent3d::spanning(p(0.0, 0.0, 0.0), p(1.0, 1.0, 1.0)).unwrap();
        let hit = e
            .intersect_line(p(-1.0, 0.5, 0.5), v(1.0, 0.0, 0.0))
            .unwrap();
        assert_eq!(
            hit,
            LineHit::Through {
                enter: 1.0,
                exit: 2.0
            }
        );
        assert_eq!(
            e.intersect_line(p(-1.0, 2.0, 0.5), v(1.0, 0.0, 0.0))
                .unwrap(),
            LineHit::Miss
        );
        let graze = e
            .intersect_line(p(0.0, 0.0, 0.0), v(1.0, -1.0, 0.0))
            .unwrap();
        assert_eq!(graze.count(), 1);
        assert!(e.intersect_line(p(0.0, 0.0, 0.0), Vec3::ZERO).is_err());
    }

    #[test]
    fn sphere_and_cone() {
        let a = Extent3d::spanning(p(0.0, 0.0, 0.0), p(2.0, 2.0, 2.0)).unwrap();
        let s = a.sphere_bound();
        assert_eq!(s.center, p(1.0, 1.0, 1.0));
        assert_eq!(s.min_radius, 1.0);
        let (axis, ang) = a.cone_bound_to(&a).unwrap();
        assert_eq!((axis, ang), (Vec3::Z, PI));
        let far = Extent3d::spanning(p(100.0, 0.0, 0.0), p(102.0, 2.0, 2.0)).unwrap();
        let (axis, ang) = a.cone_bound_to(&far).unwrap();
        assert_eq!(axis, v(100.0, 0.0, 0.0));
        assert!(ang > 0.0 && ang < 0.1);
    }

    /// Overlapping boxes whose centres are `1e-8` apart along `x`: the axis is the unit
    /// vector between the centres (they do not coincide), not `+z`. The squared offset
    /// (`1e-16`) is compared with a squared tolerance; read against a length it was none
    /// (`EC2b`).
    #[test]
    fn cone_axis_of_a_small_offset() {
        let a = Extent3d::spanning(p(0.0, 0.0, 0.0), p(2.0, 2.0, 2.0)).unwrap();
        let b = Extent3d::spanning(p(1e-8, 0.0, 0.0), p(2.0 + 1e-8, 2.0, 2.0)).unwrap();
        let (axis, ang) = a.cone_bound_to(&b).unwrap();
        assert_eq!(ang, PI);
        assert!(axis.x > 0.999_999 && axis.y.abs() < 1e-6 && axis.z.abs() < 1e-6);
    }

    #[test]
    fn predicates() {
        let e = Extent3d::spanning(p(0.0, 0.0, 0.0), p(1.0, 1.0, 1.0)).unwrap();
        assert!(e.contains_point(p(1.0 + 1e-13, 0.5, 0.5), 1e-12));
        assert!(!e.contains_point(p(1.1, 0.5, 0.5), 0.0));
        // Upstream bug kept: one end inside is enough.
        assert!(e.contains_line_seg(p(0.5, 0.5, 0.5), p(9.0, 9.0, 9.0), 0.0));
        let (on, bn) = e.is_point_on_boundary(p(0.0, 1.0, 0.5), EFF_ZERO);
        assert!(on);
        assert_eq!(bn, v(1.0, -1.0, 0.0));
        assert!(
            Extent3d::from_point(p(1.0, 1.0, 1.0))
                .unwrap()
                .is_point_sized(EFF_ZERO)
        );
        assert!(e.is_contained_by(&e, 0.0));
        let g = e.expanded(1.0).unwrap();
        assert_eq!(g.min(), p(-1.0, -1.0, -1.0));
        assert_eq!(e.shrunk(0.6), None);
        assert_eq!(e.shrunk(0.25).map(|b| b.min()), Some(p(0.25, 0.25, 0.25)));
        let g = g.expanded_relative(0.5).unwrap();
        assert_eq!(g.max(), p(3.5, 3.5, 3.5));
        assert_eq!(g.max_length(), 6.0);
        assert_eq!(g.max_dimension(), 3.5);
        assert_eq!(e.mid(), p(0.5, 0.5, 0.5));
    }

    #[test]
    fn meets_ray_handles_hits_misses_interior_and_degenerate_boxes() {
        let b = bx(0.0, 0.0, 0.0, 10.0, 10.0, 10.0);
        assert!(b.meets_ray(p(5.0, 5.0, 50.0), v(0.0, 0.0, -1.0), 1e-6));
        assert!(b.meets_ray(p(5.0, 5.0, 50.0), v(0.0, 0.0, -7.0), 1e-6));
        assert!(b.meets_ray(p(5.0, 5.0, 5.0), v(1.0, 0.0, 0.0), 1e-6));
        assert!(b.meets_ray(p(-10.0, -10.0, 5.0), v(1.0, 1.0, 0.0), 1e-6));
        // Grazing just outside the exact face is still kept within the conservative tolerance pad.
        assert!(b.meets_ray(p(10.05, 5.0, 50.0), v(0.0, 0.0, -1.0), 0.01));
        assert!(!b.meets_ray(p(5.0, 5.0, 50.0), v(0.0, 0.0, 1.0), 1e-6));
        assert!(!b.meets_ray(p(25.0, 5.0, 50.0), v(0.0, 0.0, -1.0), 1e-6));
        // Non-finite inputs return true conservatively (a box cannot hold one).
        assert!(b.meets_ray(p(f64::NAN, 5.0, 50.0), v(0.0, 0.0, -1.0), 1e-6));
    }

    /// The box of an almost-point triangle keeps a ray through it and refuses one beside it, which
    /// the padded test keeps (the pin's `ray_meets_triangle_bounds` test); a ray through a corner
    /// slantwise, where no slab is crossed exactly, is kept.
    #[test]
    fn can_meet_ray_keeps_tiny_crossings_and_refuses_near_misses() {
        let b = bx(0.0, 0.0, 1.0, 1e-12, 1e-12, 1.0);
        let up = v(0.0, 0.0, 1.0);
        assert!(b.can_meet_ray(p(1e-13, 1e-13, 0.0), up));
        assert!(!b.can_meet_ray(p(1e-11, 1e-13, 0.0), up));
        assert!(b.meets_ray(p(1e-11, 1e-13, 0.0), up, 0.0));
        // behind the ray
        assert!(!b.can_meet_ray(p(1e-13, 1e-13, 2.0), up));
        // on the box
        assert!(b.can_meet_ray(p(1e-12, 0.0, 1.0), up));
        let slant = v(0.1, 0.3, 0.7);
        assert!(b.can_meet_ray(p(0.0, 0.0, 1.0) - slant * 3.0, slant));
        assert!(!b.can_meet_ray(p(0.0, 1e-9, 1.0) - slant * 3.0, slant));
        assert!(b.can_meet_ray(p(f64::NAN, 0.0, 0.0), up));
        assert!(b.can_meet_ray(p(0.0, 0.0, 0.0), v(f64::INFINITY, 0.0, 1.0)));
        assert!(b.can_meet_ray(p(0.0, 0.0, 0.0), v(0.0, f64::NAN, 1.0)));
        // a number that is not finite wins over a slab that alone refuses the ray
        let unit = bx(0.0, 0.0, 0.0, 1.0, 1.0, 1.0);
        let along_yz = v(0.0, 1.0, 1.0);
        assert!(!unit.can_meet_ray(p(2.0, 0.0, 0.0), along_yz));
        assert!(unit.can_meet_ray(p(2.0, f64::NAN, 0.0), along_yz));
        assert!(unit.can_meet_ray(p(2.0, 0.0, 0.0), v(0.0, 1.0, f64::NAN)));
        for far in [f64::INFINITY, f64::NEG_INFINITY] {
            assert!(unit.can_meet_ray(p(far, 0.0, 0.0), along_yz));
        }
    }

    /// The entry is the distance along the ray to the padded box (the pad here is 1e-4, the
    /// floor), whatever the length of the direction; 0 from inside; `None` exactly where
    /// `meets_ray` is false; 0 for the inputs `meets_ray` keeps without clipping (the pin's
    /// test; its NaN box cannot be built here).
    #[test]
    fn ray_entry_is_the_distance_to_the_padded_box_and_agrees_with_meets_ray() {
        let b = bx(0.0, 0.0, 0.0, 10.0, 10.0, 10.0);
        let near = |got: Option<f64>, want: f64| got.is_some_and(|t| (t - want).abs() < 1e-9);
        assert!(near(
            b.ray_entry(p(5.0, 5.0, 50.0), v(0.0, 0.0, -1.0), 1e-6),
            40.0 - 1e-4
        ));
        assert!(near(
            b.ray_entry(p(5.0, 5.0, 50.0), v(0.0, 0.0, -7.0), 1e-6),
            40.0 - 1e-4
        ));
        assert!(near(
            b.ray_entry(p(5.0, 5.0, 5.0), v(1.0, 0.0, 0.0), 1e-6),
            0.0
        ));
        // along the diagonal of the xy plane: the corner (0, 0) is 10 sqrt 2 away, less the
        // pad along that diagonal
        let diagonal = b.ray_entry(p(-10.0, -10.0, 5.0), v(1.0, 1.0, 0.0), 1e-6);
        assert!(near(diagonal, (10.0 - 1e-4) * 2.0_f64.sqrt()));
        for (o, d) in [
            (p(5.0, 5.0, 50.0), v(0.0, 0.0, 1.0)),
            (p(25.0, 5.0, 50.0), v(0.0, 0.0, -1.0)),
            (p(5.0, 5.0, 50.0), v(0.0, 0.0, -1.0)),
            (p(-10.0, -10.0, 5.0), v(1.0, 1.0, 0.0)),
            (p(f64::NAN, 5.0, 50.0), v(0.0, 0.0, -1.0)),
        ] {
            assert_eq!(
                b.ray_entry(o, d, 1e-6).is_some(),
                b.meets_ray(o, d, 1e-6),
                "{o:?} {d:?}"
            );
        }
        assert_eq!(
            b.ray_entry(p(f64::NAN, 5.0, 50.0), v(0.0, 0.0, -1.0), 1e-6),
            Some(0.0)
        );
    }

    #[test]
    fn non_finite_ends_are_refused() {
        let inf = f64::INFINITY;
        assert_eq!(Extent3d::from_bounds(0.0, 0.0, 0.0, 1.0, inf, 1.0), None);
        assert_eq!(
            Extent3d::from_bounds(f64::NAN, 0.0, 0.0, 1.0, 1.0, 1.0),
            None
        );
        assert_eq!(Extent3d::from_bounds(0.0, 0.0, 2.0, 1.0, 1.0, 1.0), None);
        assert_eq!(
            Extent3d::spanning(p(0.0, 0.0, 0.0), p(-inf, 0.0, 0.0)),
            None
        );
        assert_eq!(Extent3d::from_point(p(0.0, f64::NAN, 0.0)), None);
        let b = bx(0.0, 0.0, 0.0, 1.0, 1.0, 1.0);
        assert_eq!(
            bx(0.0, 0.0, 0.0, f64::MAX, 1.0, 1.0).expanded(f64::MAX),
            None
        );
        assert_eq!(b.expanded(inf), None);
        assert_eq!(b.expanded(f64::NAN), Some(b));
        assert_eq!(b.expanded_relative(-1.0), Some(b));
        assert_eq!(b.expanded(0.5), Some(bx(-0.5, -0.5, -0.5, 1.5, 1.5, 1.5)));
    }
}
