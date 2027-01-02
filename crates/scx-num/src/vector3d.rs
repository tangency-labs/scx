// Moved from solidcore `solidcore/crates/solidcore/src/geom/vector3d.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: `source/SMLib/inc/SmVector3d.h`,
// `source/SMLib/src/SmVector3d.cpp`, `source/SMLib/src/SmMath.cpp`.
// Changes: `is_valid_double` private; errors are `NumError`; paths. NLib's control-point
// sentinels are gone (57 F12): no `NOZ`/`NOW`, `SmVector3d(double *, bool fromNL)` or `Is2d`
// (homogeneous points live in `scx-nurbs`, a 2D point is a `Point2`), and the test
// `operators_and_predicates` drops their cases. No `SM_UNDEF_DOUBLE` sentinel
// (`docs/01-architecture.md` §10.1): `UNDEF`, `set_uninitialized` and `is_initialized` are
// gone (an unset vector is `None`), `is_undef` is `is_invalid` without the sentinel test, and
// `approx_eq` loses its two-unset-vectors case; the test `upstream_my_test_vector3d` drops
// its unset-vector checks and `operators_and_predicates` its `UNDEF` cases.
// Then the transcendental functions became `fmath`'s (correctly rounded, the same bits on every
// platform) in place of the C library's, so results may differ from the pin's in the last bit.
// Then `component(usize)` (0.0 past 2) and `component_mut` became `Index<Axis>` and
// `IndexMut<Axis>` on `Vec3` and `Point3`. Angle tolerances are radians:
// `is_parallel_to(o, max_angle)`, `is_perpendicular_to(o, max_angle)`, and
// `alignment(o, max_angle) -> Alignment` in place of `parallel_sense`'s `(bool, Option<bool>)`.
// Then `Point3::value_cmp` is new.
//! Three-dimensional vectors, points and unit vectors ([`Vec3`] / [`Point3`] /
//! [`UnitVec3`]): affine arithmetic, lengths,
//! angles, projections, rotation, orthonormal frames and derivatives of unit vectors,
//! plus the guarded scalar math helpers of `SmMath.cpp`.
//!
//! Upstream: `source/SMLib/inc/SmVector3d.h`, `source/SMLib/src/SmVector3d.cpp`,
//! `source/SMLib/src/SmMath.cpp`.
//!
//! | Rust                                         | Upstream                                         |
//! |----------------------------------------------|--------------------------------------------------|
//! | [`Vec3`]                                     | `SmVector3d`                                     |
//! | [`Point3`]                                   | `SmPoint3d` (same class upstream; here distinct) |
//! | [`UnitVec3`]                                 | a unitized `SmVector3d`                          |
//! | [`Vec3::new`]                                | `SmVector3d(double, double, double)`, `Set`      |
//! | [`Vec3::from_array`], `From<[f64; 3]>`       | `SmVector3d(double *)`                           |
//! | `Point3 - Point3`                            | `SmVector3d(const SmPoint3d&, const SmPoint3d&)` |
//! | `From<Vec2>`                                 | `SmVector3d(const SmVector2d&)`                  |
//! | `Copy` / assignment, `core::mem::swap`       | copy constructor, `operator=`, `Copy`, `Swap`    |
//! | [`Vec3::is_invalid`]                         | `IsUndef` (without `SM_UNDEF_DOUBLE`)            |
//! | [`Vec3::is_zero`]                            | `IsZero`                                         |
//! | [`Vec3::length_squared`], [`Vec3::length`]   | `LengthSquared`, `Length`                        |
//! | [`Vec3::dot`]                                | `Dot`                                            |
//! | [`Vec3::cross`]                              | `operator*(const SmVector3d&, const SmVector3d&)` |
//! | `Neg`, `Add`, `Sub`                          | `operator-(v)`, `operator+`, `operator-`         |
//! | `Mul<f64>`, `f64 * Vec3`, `Div<f64>`         | `operator*(v, d)`, `operator*(d, v)`, `operator/` |
//! | `AddAssign`, `SubAssign`, `MulAssign`, `DivAssign` | `operator+=`, `operator-=`, `operator*=`, `operator/=` |
//! | [`Vec3::normalized`]                         | `Unitize`                                        |
//! | [`Vec3::triple_product`]                     | `TripleProduct`                                  |
//! | [`Vec3::normal_in_plane`]                    | `NormalInPlane`                                  |
//! | [`Vec3::max_dimension`], [`Vec3::min_dimension`] | `GetMaxDimension`, `GetMinDimension`         |
//! | [`Vec3::is_parallel_to`], [`Vec3::alignment`] | `IsParallelTo`                                  |
//! | [`Vec3::is_perpendicular_to`]                | `IsPerpendicularTo`                              |
//! | [`Vec3::project_to_plane`]                   | `ProjectToPlane`                                 |
//! | [`Point3::project_point_to_plane`]           | `ProjectPointToPlane`                            |
//! | [`Vec3::rotate_project_to_plane`]            | `RotateProjectToPlane`                           |
//! | [`Point3::rotate_project_point_to_plane`]    | `RotateProjectPointToPlane`                      |
//! | [`Vec3::perspective_project_to_plane`]       | `PerspectiveProjectToPlane`                      |
//! | [`Point3::perspective_project_point_to_plane`] | `PerspectiveProjectPointToPlane`                 |
//! | [`Point3::distance`], [`Point3::distance_squared`] | `DistanceBetween`, `DistanceBetweenSquared` |
//! | [`Point3::closer_than`]                      | `CloserThan`                                     |
//! | [`Vec3::multiply`]                           | `Multiply`                                       |
//! | [`Vec3::derivative_of_cross_product`]        | `DerivativeOfCrossProduct`                       |
//! | [`Vec3::solve_two_linear_equations`]         | `SolveTwoLinearEquations`                        |
//! | `v[Axis::X]` ([`Axis`], `Index`/`IndexMut`)   | `operator[] const`, `operator[]`                 |
//! | [`Vec3::approx_eq`]                          | `operator==`                                     |
//! | [`Vec3::is_inside_sector`]                   | `IsInsideSector`                                 |
//! | [`Vec3::make_unit_ortho_vectors`]            | `MakeUnitOrthoVectors`                           |
//! | [`Vec3::rotate_vec_about_axis`]              | `RotateVecAboutAxis`                             |
//! | [`Vec3::unitized_derivative`]                | `UnitizedDerivative`                             |
//! | [`Vec3::unitized_derivative2`]               | `UnitizedDerivative2`                            |
//! | [`Vec3::unitized_derivative3`]               | `UnitizedDerivative3`                            |
//! | [`Vec3::angle_between`]                      | `AngleBetween`                                   |
//! | [`Vec3::ccw_angle_between`]                  | `CCWAngleBetween`                                |
//! | [`Vec3::signed_unit_angle`]                  | not upstream: oriented angle of unit directions   |
//! | [`Vec3::square_turn`]                        | (none)                                           |
//! | [`Vec3::is_colinear_with`]                   | `IsColinearWith`                                 |
//! | [`sqrt`], [`cbrt`], [`acos`], [`asin`]       | `sm_sqrt`, `sm_cbrt`, `sm_acos`, `sm_asin` (`smos_Sqrt`, `smos_CubeRoot`, `smos_ArcCosine`, `smos_ArcSine`) |
//!
//! Deviations:
//! - Out-params and `SmStatus` become return values. `SM_ERR_INVALID_INPUT` is
//!   [`NumError::InvalidInput`]; `SM_ERR` is [`NumFailure`](crate::error::NumFailure) with code 1001.
//! - Points and vectors are distinct types (upstream: one class); only affine operations
//!   exist between them (`Point3 - Point3 = Vec3`, `Point3 ± Vec3 = Point3`).
//! - `Unitize` updates the vector in place and, for a zero vector, stores `(0, 0, 1)`
//!   and returns an error. [`Vec3::normalized`] returns `Option<UnitVec3>`: `None` for a
//!   vector of negligible length or with a component not finite; a vector whose squared
//!   length overflows is scaled first, so it keeps its direction (upstream answers zero).
//!   [`Vec3::make_unit_ortho_vectors`] inherits that, and answers no partial frame on
//!   failure (upstream's out-params as written before the error are not reproduced).
//! - The vector is generic over its scalar (`Vec3<T = f64>`): the series' and interval
//!   vectors (upstream's `series::V3` and `interval_vector`) are `Vec3<T>` and `Vec3<Ivl>`.
//! - `UnitizedDerivative2`/`3` return `SM_ERR` *and* the input derivatives for a
//!   degenerate `self`; the Rust versions return `Err(inputs)` so callers that ignore
//!   the status (`.unwrap_or_else(|d| d)`) see the same values.
//! - Angles are radians. `IsParallelTo`'s degree tolerance and its optional anti-parallel
//!   out-flag are [`Vec3::alignment`]'s radian threshold and [`Alignment`].
//! - Upstream's tolerant `operator==` is [`Vec3::approx_eq`]; Rust `==`
//!   (`PartialEq`) is exact component equality.
//! - `Default` is the zero vector. Upstream's default constructor gives an unset vector
//!   (all components `SM_UNDEF_DOUBLE`); here an unset vector is an `Option<Vec3>`.
//! - `operator[]` takes an [`Axis`], so no index is out of range. Upstream's `operator[] const`
//!   answered `0.0` above 2 and the non-const one dereferenced `NULL`.
//! - `operator/=` keeps the vector unchanged when `|d|` is negligible against every
//!   component; `operator/` always divides. `DivAssign` and `Div` differ the same way.
//! - A failed angle comparison gives no alignment and cannot establish membership
//!   in a sector. A projection along the axis still counts as a zero turn.
//! - `SM_ASSERT_BREAK` checks and `sm_*`'s `ERR(SM_ERR)` logging are compiled out
//!   upstream (release build) and omitted.

use core::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Sub, SubAssign};

use crate::error::{Invalid, NumError, NumFailure, Result};
use crate::interval::Ivl;
use crate::math::{BIG_DOUBLE, EFF_ZERO, EFF_ZERO_SQ, PI};
use crate::tol;
use crate::vector2d::{Point2, Vec2};

/// How far from square a unit cross product may be to a unit vector it was made of, and still be
/// kept as it is. Of two vectors at least a tenth of a radian apart it was never more than 3.5
/// roundings off, over 200,000 pairs at each of six angles.
const SQUARE_ROUNDINGS: f64 = 4.0 * f64::EPSILON;

// ---- SmMath.cpp ----------------------------------------------------------------------

/// `sm_sqrt` (`smos_Sqrt`): square root that maps every non-positive input to `0.0`
/// (upstream also flags an error below `-SM_EFF_ZERO_SQ`).
#[must_use]
#[inline]
pub fn sqrt(x: f64) -> f64 {
    if x <= 0.0 { 0.0 } else { x.sqrt() }
}

/// `sm_cbrt` (`smos_CubeRoot`): cube root.
#[must_use]
pub fn cbrt(x: f64) -> f64 {
    crate::fmath::cbrt(x)
}

/// `sm_acos` (`smos_ArcCosine`): arc cosine clamped to `0` / `PI` for arguments
/// outside `(-1, 1)` (upstream also flags an error beyond `1 + SM_EFF_ZERO`).
#[must_use]
pub fn acos(x: f64) -> f64 {
    if x >= 1.0 {
        return 0.0;
    }
    if x <= -1.0 {
        return PI;
    }
    crate::fmath::acos(x)
}

/// `sm_asin` (`smos_ArcSine`): arc sine clamped to `±PI/2` for arguments outside
/// `(-1, 1)` (upstream also flags an error beyond `1 + SM_EFF_ZERO`).
#[must_use]
pub fn asin(x: f64) -> f64 {
    if x >= 1.0 {
        return PI / 2.0;
    }
    if x <= -1.0 {
        return -PI / 2.0;
    }
    crate::fmath::asin(x)
}

/// `SM_IS_VALID_DOUBLE(a)`: not NaN, finite and within `±SM_BIG_DOUBLE / 100`.
fn is_valid_double(a: f64) -> bool {
    // `(a) == (a)` is `!a.is_nan()`.
    !a.is_nan()
        && (-f64::MAX..=f64::MAX).contains(&a)
        && ((-BIG_DOUBLE / 100.0)..=(BIG_DOUBLE / 100.0)).contains(&a)
}

// ---- Types ---------------------------------------------------------------------------

/// A 3D displacement or direction (`SmVector3d` in its vector role), over the scalar `T`:
/// `f64` unless stated, [`Ivl`] for an enclosure, a series coefficient for a jet.
///
/// Linear: vectors add, subtract, negate and scale. A position is a [`Point3`].
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Vec3<T = f64> {
    /// X component.
    pub x: T,
    /// Y component.
    pub y: T,
    /// Z component.
    pub z: T,
}

/// A 3D position (`SmPoint3d`, one class with `SmVector3d` upstream), over the scalar `T`.
///
/// Affine: `point - point` is a [`Vec3`], `point + vec` and `point - vec` are points, and two
/// points do not add. A weighted sum of points is [`Point3::affine_combination`].
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Point3<T = f64> {
    /// X coordinate.
    pub x: T,
    /// Y coordinate.
    pub y: T,
    /// Z coordinate.
    pub z: T,
}

/// A coordinate axis of 3-space: what indexes a [`Vec3`] or a [`Point3`] (`v[Axis::Y]`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Axis {
    /// The x axis.
    X,
    /// The y axis.
    Y,
    /// The z axis.
    Z,
}

impl Axis {
    /// Every axis, in x, y, z order.
    pub const ALL: [Self; 3] = [Self::X, Self::Y, Self::Z];

    /// Put this axis last by a cyclic permutation. The first two components
    /// span the transverse plane in right-handed order (YZ, ZX or XY).
    #[must_use]
    pub fn cyclic_to_last<T>(self, [x, y, z]: [T; 3]) -> [T; 3] {
        match self {
            Self::X => [y, z, x],
            Self::Y => [z, x, y],
            Self::Z => [x, y, z],
        }
    }

    /// Restore XYZ order after [`Self::cyclic_to_last`].
    #[must_use]
    pub fn cyclic_from_last<T>(self, [u, v, h]: [T; 3]) -> [T; 3] {
        match self {
            Self::X => [h, u, v],
            Self::Y => [v, h, u],
            Self::Z => [u, v, h],
        }
    }
}

/// How two directions lie ([`Vec3::alignment`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Alignment {
    /// Parallel and pointing the same way.
    Same,
    /// Parallel and pointing opposite ways.
    Opposite,
    /// Not parallel, or one has no direction.
    Neither,
}

/// A direction: a [`Vec3`] of length 1 (its square within [`EFF_ZERO_SQ`] of 1), every
/// component finite. Made by [`Vec3::normalized`]; read through `Deref` (every `Vec3`
/// method) or [`UnitVec3::as_vec`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UnitVec3(Vec3);

impl<T> Vec3<T> {
    /// Creates a vector from its components (`SmVector3d(dX, dY, dZ)`, `Set`).
    #[must_use]
    pub const fn new(x: T, y: T, z: T) -> Self {
        Self { x, y, z }
    }

    /// The vector with each component mapped by `f`, in x, y, z order.
    #[must_use]
    pub fn map<U>(self, mut f: impl FnMut(T) -> U) -> Vec3<U> {
        Vec3::new(f(self.x), f(self.y), f(self.z))
    }

    /// The point this displacement reaches from the origin: the same coordinates.
    #[must_use]
    pub fn to_point(self) -> Point3<T> {
        Point3::new(self.x, self.y, self.z)
    }
}

impl<T: Copy> Vec3<T> {
    /// Creates a vector from `[x, y, z]` (`SmVector3d(double *)`).
    #[must_use]
    pub const fn from_array(a: [T; 3]) -> Self {
        Self::new(a[0], a[1], a[2])
    }

    /// Components as an array `[x, y, z]`.
    #[must_use]
    pub const fn to_array(self) -> [T; 3] {
        [self.x, self.y, self.z]
    }

    /// The vector with every component `v`.
    #[must_use]
    pub const fn splat(v: T) -> Self {
        Self::new(v, v, v)
    }
}

impl<T: Copy + Add<Output = T> + Mul<Output = T>> Vec3<T> {
    /// Dot product, `(x*o.x) + (y*o.y) + (z*o.z)` (`Dot`).
    #[must_use]
    pub fn dot(self, o: Self) -> T {
        (self.x * o.x) + (self.y * o.y) + (self.z * o.z)
    }
}

impl<T: Copy + Sub<Output = T> + Mul<Output = T>> Vec3<T> {
    /// Cross product `self × o` (upstream `operator*` on two vectors).
    #[must_use]
    pub fn cross(self, o: Self) -> Self {
        Self::new(
            (self.y * o.z) - (self.z * o.y),
            (self.z * o.x) - (self.x * o.z),
            (self.x * o.y) - (self.y * o.x),
        )
    }
}

impl<T> Point3<T> {
    /// Creates a point from its coordinates.
    #[must_use]
    pub const fn new(x: T, y: T, z: T) -> Self {
        Self { x, y, z }
    }

    /// The point with each coordinate mapped by `f`, in x, y, z order.
    #[must_use]
    pub fn map<U>(self, mut f: impl FnMut(T) -> U) -> Point3<U> {
        Point3::new(f(self.x), f(self.y), f(self.z))
    }

    /// The displacement from the origin to this point: the same coordinates.
    #[must_use]
    pub fn to_vec(self) -> Vec3<T> {
        Vec3::new(self.x, self.y, self.z)
    }
}

impl<T: Copy> Point3<T> {
    /// Creates a point from `[x, y, z]`.
    #[must_use]
    pub const fn from_array(a: [T; 3]) -> Self {
        Self::new(a[0], a[1], a[2])
    }

    /// Coordinates as an array `[x, y, z]`.
    #[must_use]
    pub const fn to_array(self) -> [T; 3] {
        [self.x, self.y, self.z]
    }
}

/// Whether each of `x`, `y` and `z` is finite.
fn finite(x: f64, y: f64, z: f64) -> bool {
    x.is_finite() && y.is_finite() && z.is_finite()
}

impl Point3 {
    /// The origin.
    pub const ORIGIN: Self = Self::new(0.0, 0.0, 0.0);

    /// True when any coordinate is NaN, infinite or beyond `±SM_BIG_DOUBLE / 100`
    /// (`IsUndef`, less its `SM_UNDEF_DOUBLE` test).
    #[must_use]
    pub fn is_invalid(self) -> bool {
        self.to_vec().is_invalid()
    }

    /// Whether every coordinate is finite.
    #[must_use]
    pub fn is_finite(self) -> bool {
        finite(self.x, self.y, self.z)
    }

    /// Largest absolute coordinate (`GetMaxDimension`).
    #[must_use]
    pub fn max_dimension(self) -> f64 {
        self.to_vec().max_dimension()
    }

    /// How far this point stands from `origin` along `direction`: `(self - origin) . direction`,
    /// as many lengths as `direction` is long (a unit direction gives the distance itself).
    /// Negative behind `origin`.
    #[must_use]
    pub fn distance_along(self, origin: Self, direction: Vec3) -> f64 {
        (self - origin).dot(direction)
    }

    /// Distance between two points (`DistanceBetween`).
    #[must_use]
    pub fn distance(self, o: Self) -> f64 {
        sqrt(self.distance_squared(o))
    }

    /// Squared distance between two points (`DistanceBetweenSquared`).
    #[must_use]
    pub fn distance_squared(self, o: Self) -> f64 {
        (self.x - o.x) * (self.x - o.x)
            + (self.y - o.y) * (self.y - o.y)
            + (self.z - o.z) * (self.z - o.z)
    }

    /// True when the distance to `o` is at most `max` (`CloserThan`).
    ///
    /// Rejects early when any coordinate difference alone exceeds `max`.
    #[must_use]
    pub fn closer_than(self, max: f64, o: Self) -> bool {
        !((self.x - o.x).abs() > max
            || (self.y - o.y).abs() > max
            || (self.z - o.z).abs() > max
            || self.distance_squared(o) > max * max)
    }

    /// The order of places: by `x`, then `y`, then `z`, each by [`value_cmp`](crate::value_cmp), so
    /// equal points are level whatever the signs of their zeros. Not upstream.
    #[must_use]
    #[inline]
    pub fn value_cmp(self, o: Self) -> core::cmp::Ordering {
        crate::value_cmp(self.x, o.x)
            .then_with(|| crate::value_cmp(self.y, o.y))
            .then_with(|| crate::value_cmp(self.z, o.z))
    }

    /// Upstream's tolerant equality (`operator==`) on points: the L1 distance is below
    /// `EFF_ZERO * (1 + self.max_dimension())`. Not symmetric in general.
    #[must_use]
    pub fn approx_eq(self, o: Self) -> bool {
        self.to_vec().approx_eq(o.to_vec())
    }

    /// The point `t` of the way from `self` to `q`: `self + (q - self) t`, exactly `self` at 0.
    #[must_use]
    pub fn lerp(self, q: Self, t: f64) -> Self {
        self + (q - self) * t
    }

    /// The point halfway between `self` and `q`: `(self + q) / 2`, coordinate by coordinate.
    #[must_use]
    pub fn midpoint(self, q: Self) -> Self {
        Self::new(
            (self.x + q.x) * 0.5,
            (self.y + q.y) * 0.5,
            (self.z + q.z) * 0.5,
        )
    }

    /// The weighted sum `Σ wᵢ pᵢ` of points whose weights sum to 1 (a barycentric or de Boor
    /// step), summed coordinate by coordinate in the order given. The weights are not
    /// checked: a sum other than 1 moves the result with the origin. The origin for no points.
    #[must_use]
    pub fn affine_combination(terms: &[(Self, f64)]) -> Self {
        terms.iter().fold(Self::ORIGIN, |s, &(p, w)| {
            Self::new(s.x + p.x * w, s.y + p.y * w, s.z + p.z * w)
        })
    }

    /// The point projected along the unit `plane_normal` onto the plane through
    /// `plane_point` (`ProjectPointToPlane`).
    #[must_use]
    pub fn project_point_to_plane(self, plane_point: Self, plane_normal: Vec3) -> Self {
        let diff = self - plane_point;
        self - plane_normal * diff.dot(plane_normal)
    }

    /// The point rotated about the line (`rotate_point`, unit `rotate_axis`) into the
    /// plane through it spanned by `rotate_axis` and the unit `x_axis`
    /// (`RotateProjectPointToPlane`).
    #[must_use]
    pub fn rotate_project_point_to_plane(
        self,
        rotate_point: Self,
        rotate_axis: Vec3,
        x_axis: Vec3,
    ) -> Self {
        let diff = self - rotate_point;
        rotate_point + rotate_axis * diff.dot(rotate_axis) + x_axis * diff.dot(x_axis)
    }

    /// The point projected towards `eye_point` onto the viewing plane (`plane_point`,
    /// unit `plane_normal`) (`PerspectiveProjectPointToPlane`).
    #[must_use]
    pub fn perspective_project_point_to_plane(
        self,
        plane_point: Self,
        plane_normal: Vec3,
        eye_point: Self,
    ) -> Self {
        let eye_plane_diff = plane_point - eye_point;
        let eye_point_diff = self - eye_point;
        eye_point
            + eye_point_diff * (eye_plane_diff.dot(plane_normal) / eye_point_diff.dot(plane_normal))
    }
}

impl<T> core::ops::Index<Axis> for Vec3<T> {
    type Output = T;
    fn index(&self, axis: Axis) -> &T {
        match axis {
            Axis::X => &self.x,
            Axis::Y => &self.y,
            Axis::Z => &self.z,
        }
    }
}

impl<T> core::ops::IndexMut<Axis> for Vec3<T> {
    fn index_mut(&mut self, axis: Axis) -> &mut T {
        match axis {
            Axis::X => &mut self.x,
            Axis::Y => &mut self.y,
            Axis::Z => &mut self.z,
        }
    }
}

impl<T> core::ops::Index<Axis> for Point3<T> {
    type Output = T;
    fn index(&self, axis: Axis) -> &T {
        match axis {
            Axis::X => &self.x,
            Axis::Y => &self.y,
            Axis::Z => &self.z,
        }
    }
}

impl<T> core::ops::IndexMut<Axis> for Point3<T> {
    fn index_mut(&mut self, axis: Axis) -> &mut T {
        match axis {
            Axis::X => &mut self.x,
            Axis::Y => &mut self.y,
            Axis::Z => &mut self.z,
        }
    }
}

impl UnitVec3 {
    /// A vector the caller has checked is unit within a few roundings, kept as it is (no
    /// division, so an exact image stays exact).
    pub(crate) const fn kept(v: Vec3) -> Self {
        Self(v)
    }

    /// `v` kept as it is, to the bit, when it is finite and unit within
    /// [`AXIS_TOLERANCE`](crate::frame::AXIS_TOLERANCE) (`|v · v - 1|`, the frame's rule): a
    /// stored unit vector read back without a second rounding ([`Vec3::normalized`] would
    /// divide again and may move it an ulp). `None` otherwise.
    #[must_use]
    pub fn checked(v: Vec3) -> Option<Self> {
        let ok = v.is_finite() && (v.length_squared() - 1.0).abs() <= crate::frame::AXIS_TOLERANCE;
        ok.then_some(Self(v))
    }

    /// `self × other` for two square unit vectors, which is unit within rounding.
    pub(crate) fn cross_square(self, other: Self) -> Self {
        Self(self.0.cross(other.0))
    }

    /// Whether `self`, a unit cross product of `x` with another vector, is square to `x` within
    /// [`SQUARE_ROUNDINGS`]. It is not where the product was short, as of two directions nearly
    /// along one line: made unit, its rounding grows by one over the sine of their angle.
    pub(crate) fn is_square_to(self, x: Self) -> bool {
        self.dot(*x).abs() <= SQUARE_ROUNDINGS
    }

    /// Unit X.
    pub const X: Self = Self(Vec3::X);
    /// Unit Y.
    pub const Y: Self = Self(Vec3::Y);
    /// Unit Z.
    pub const Z: Self = Self(Vec3::Z);

    /// The direction as a plain vector.
    #[must_use]
    #[inline]
    pub const fn as_vec(self) -> Vec3 {
        self.0
    }
}

impl core::ops::Deref for UnitVec3 {
    type Target = Vec3;
    #[inline]
    fn deref(&self) -> &Vec3 {
        &self.0
    }
}

impl From<UnitVec3> for Vec3 {
    #[inline]
    fn from(u: UnitVec3) -> Self {
        u.0
    }
}

/// The reverse direction, still unit.
impl Neg for UnitVec3 {
    type Output = Self;
    fn neg(self) -> Self {
        Self(-self.0)
    }
}

/// The direction scaled to a vector of length `|d|`.
impl Mul<f64> for UnitVec3 {
    type Output = Vec3;
    fn mul(self, d: f64) -> Vec3 {
        self.0 * d
    }
}

/// The direction scaled to a vector of length `|d|`.
impl Mul<UnitVec3> for f64 {
    type Output = Vec3;
    fn mul(self, u: UnitVec3) -> Vec3 {
        self * u.0
    }
}

/// `x^2`, enclosed with a nonnegative lower bound. Not [`Ivl::square`], though the two agree
/// wherever the ends are numbers in order: of ends out of order this one still takes the products,
/// where that one gives the whole line, and solidcore's recorded norms (difftest `v_ops`) have such
/// ends and hold them to their bits.
fn square(x: Ivl) -> Ivl {
    let s = x * x;
    Ivl::new(s.lo.max(0.0), s.hi)
}

/// Enclosures: each component an [`Ivl`] holding the true value. (Formerly
/// `interval_vector`'s free functions over `[Ivl; 3]`, the same operations in the same order.)
impl Vec3<Ivl> {
    /// `|self|^2`, each component squared over its own interval ([`Ivl::square`]).
    #[must_use]
    pub fn norm_squared(self) -> Ivl {
        let s = self.x.square() + self.y.square() + self.z.square();
        Ivl::new(s.lo.max(0.0), s.hi)
    }

    /// `|self|`, enclosed with nonnegative squared components.
    #[must_use]
    pub fn norm(self) -> Ivl {
        (square(self.x) + square(self.y) + square(self.z)).sqrt()
    }

    /// A unit direction, enclosed, when the norm is finite and bounded away from zero.
    #[must_use]
    pub fn unit(self) -> Option<Self> {
        let length = self.norm();
        if !length.is_finite() || length.lo <= 0.0 {
            return None;
        }
        Some(self.map(|v| v / length))
    }

    /// The componentwise interval hull of `self` and `o`.
    #[must_use]
    pub fn hull(self, o: Self) -> Self {
        Self::new(self.x.hull(o.x), self.y.hull(o.y), self.z.hull(o.z))
    }
}

// ---- Vec3 ----------------------------------------------------------------------------

impl Vec3 {
    /// The zero vector.
    pub const ZERO: Self = Self::new(0.0, 0.0, 0.0);
    /// Unit X axis.
    pub const X: Self = Self::new(1.0, 0.0, 0.0);
    /// Unit Y axis.
    pub const Y: Self = Self::new(0.0, 1.0, 0.0);
    /// Unit Z axis.
    pub const Z: Self = Self::new(0.0, 0.0, 1.0);

    /// Orient an undirected axis toward the positive side of its largest component, keeping
    /// its length. Components within a relative 1e-9 of the largest magnitude tie in X, Y, Z
    /// order, at any scale, so a zero component never decides; the zero vector stays as it is.
    #[must_use]
    pub fn canonical_axis_direction(self) -> Self {
        let coordinates = self.to_array();
        let largest = coordinates
            .iter()
            .fold(0.0_f64, |size, coordinate| size.max(coordinate.abs()));
        match coordinates
            .iter()
            .find(|coordinate| coordinate.abs() >= largest * (1.0 - 1e-9))
        {
            Some(coordinate) if *coordinate < 0.0 => -self,
            _ => self,
        }
    }

    /// The unit direction of an undirected axis, oriented as [`Vec3::canonical_axis_direction`]
    /// orients it: the vector divided by its length. `None` for a vector no longer than
    /// `min_length` or one whose length is not finite.
    #[must_use]
    pub fn unit_axis_direction(self, min_length: f64) -> Option<UnitVec3> {
        let length = self.length();
        (length > min_length && length.is_finite())
            .then(|| UnitVec3((self / length).canonical_axis_direction()))
    }

    /// Whether every component is finite.
    #[must_use]
    pub fn is_finite(self) -> bool {
        finite(self.x, self.y, self.z)
    }
    /// True when any component is NaN, infinite or beyond `±SM_BIG_DOUBLE / 100`
    /// (`IsUndef`, less its `SM_UNDEF_DOUBLE` test).
    #[must_use]
    pub fn is_invalid(self) -> bool {
        !is_valid_double(self.x) || !is_valid_double(self.y) || !is_valid_double(self.z)
    }

    /// True when the length is below `tol` (`IsZero`; upstream default `tol` is
    /// [`EFF_ZERO`]).
    #[must_use]
    pub fn is_zero(self, tol: f64) -> bool {
        self.length_squared() < tol * tol
    }

    /// Squared Euclidean length, `(x*x) + (y*y) + (z*z)` (`LengthSquared`).
    #[must_use]
    #[inline]
    pub fn length_squared(self) -> f64 {
        (self.x * self.x) + (self.y * self.y) + (self.z * self.z)
    }

    /// Euclidean length (`Length`).
    #[must_use]
    #[inline]
    pub fn length(self) -> f64 {
        sqrt(self.length_squared())
    }

    /// Not upstream: the Euclidean length with the squares summed smallest first, so it is
    /// the same to the bit for any order and signs of the components: a signed permutation
    /// of a vector, or its scale by a power of two, keeps its length exactly. For a stretch
    /// that must be exact under an exact map ([`crate::frame::Frame::transformed`]).
    #[must_use]
    pub fn length_any_order(self) -> f64 {
        let (mut a, mut b, mut c) = (self.x * self.x, self.y * self.y, self.z * self.z);
        if a > b {
            core::mem::swap(&mut a, &mut b);
        }
        if b > c {
            core::mem::swap(&mut b, &mut c);
        }
        if a > b {
            core::mem::swap(&mut a, &mut b);
        }
        sqrt((a + b) + c)
    }

    /// The unit vector in this direction (`Unitize`): `None` for a vector whose squared
    /// length is below [`EFF_ZERO_SQ`] or with a component that is not finite.
    ///
    /// A vector whose squared length is within [`EFF_ZERO_SQ`] of 1 is returned unchanged.
    /// One whose squared length overflows is scaled first, as [`Vec3::length_and_unit`]
    /// scales it, so every finite vector longer than the threshold has its direction.
    #[must_use]
    #[inline]
    pub fn normalized(self) -> Option<UnitVec3> {
        let len_sq = self.length_squared();
        if len_sq.is_finite() {
            // A finite square means finite components.
            (len_sq >= EFF_ZERO_SQ).then(|| UnitVec3(self.unitize_nonzero(len_sq)))
        } else {
            self.normalized_overflowing()
        }
    }

    /// [`Vec3::normalized`] for a vector whose squared length is not finite: one that
    /// overflows is scaled first, one with a component not finite has no direction. Out of
    /// line, so the common case stays small enough to inline.
    #[cold]
    #[inline(never)]
    fn normalized_overflowing(self) -> Option<UnitVec3> {
        self.length_and_unit().map(|(_, unit)| unit)
    }

    /// Upstream's in-place `Unitize` result with the status ignored: the unit vector,
    /// or `(0, 0, 1)` for a zero-length vector; NaN or overflow as upstream gives them.
    /// Kept private for the bodies ported with it; callers use [`Vec3::normalized`].
    fn unit_or_z(self) -> Self {
        let len_sq = self.length_squared();
        if len_sq < EFF_ZERO_SQ {
            Self::Z
        } else {
            self.unitize_nonzero(len_sq)
        }
    }

    /// The length and the unit direction of a vector of any finite length (not upstream). The
    /// vector is first divided by its largest absolute coordinate, so its squared length lies
    /// in `[1, 3]` and neither overflows nor underflows, then made unit as [`Vec3::normalized`]
    /// makes it. The direction is exact at every finite length; the length is infinite past
    /// `f64::MAX` and rounds to 0 below the smallest positive `f64`.
    ///
    /// `None` for a coordinate that is not finite, or the zero vector.
    #[must_use]
    pub fn length_and_unit(self) -> Option<(f64, UnitVec3)> {
        let scale = self.max_dimension();
        if !(self.is_finite() && scale > 0.0) {
            return None;
        }
        let scaled = self / scale;
        let len_sq = scaled.length_squared();
        Some((
            scale * sqrt(len_sq),
            UnitVec3(scaled.unitize_nonzero(len_sq)),
        ))
    }

    /// A direction square to this one, the app's rule for a cross axis nobody chose (not
    /// upstream): square to X too, or to Y where this points within about 26 degrees of X
    /// (`|x| >= 0.9`, read on the vector as it is, so give it unit). Z for a vector with no
    /// direction. A saved design's axes follow from this rule, so it does not change.
    #[must_use]
    pub fn any_perp(self) -> UnitVec3 {
        let across = if self.x.abs() < 0.9 { Self::X } else { Self::Y };
        self.cross(across).normalized().unwrap_or(UnitVec3::Z)
    }

    /// The cosine between two directions, each longer than `min_length` (the pin's,
    /// #21872). `None` for a length not finite or not above `min_length`, or a `min_length`
    /// negative or not finite.
    #[must_use]
    pub fn direction_cosine(self, other: Self, min_length: f64) -> Option<f64> {
        if !min_length.is_finite() || min_length < 0.0 {
            return None;
        }
        let (la, a) = self.length_and_unit()?;
        let (lb, b) = other.length_and_unit()?;
        if !la.is_finite() || !lb.is_finite() || la <= min_length || lb <= min_length {
            return None;
        }
        let cosine = a.dot(*b);
        cosine.is_finite().then_some(cosine)
    }

    fn unitize_nonzero(self, len_sq: f64) -> Self {
        if (len_sq - 1.0).abs() > EFF_ZERO_SQ {
            let len = sqrt(len_sq);
            Self::new(self.x / len, self.y / len, self.z / len)
        } else {
            self
        }
    }

    /// Triple product `self · (b × c)` (`TripleProduct`).
    #[must_use]
    pub fn triple_product(self, b: Self, c: Self) -> f64 {
        self.x * ((b.y * c.z) - (b.z * c.y))
            + self.y * ((b.z * c.x) - (b.x * c.z))
            + self.z * ((b.x * c.y) - (b.y * c.x))
    }

    /// `(self × v) × self`: a vector normal to `self` in the plane of `self` and `v`
    /// (`NormalInPlane`).
    #[must_use]
    pub fn normal_in_plane(self, v: Self) -> Self {
        let (x, y, z) = (self.x, self.y, self.z);
        Self::new(
            y * ((v.x * y) - (v.y * x)) - z * ((v.z * x) - (v.x * z)),
            z * ((v.y * z) - (v.z * y)) - x * ((v.x * y) - (v.y * x)),
            x * ((v.z * x) - (v.x * z)) - y * ((v.y * z) - (v.z * y)),
        )
    }

    /// Largest absolute coordinate (`GetMaxDimension`).
    #[must_use]
    pub fn max_dimension(self) -> f64 {
        let mut d = if self.x.abs() > self.y.abs() {
            self.x.abs()
        } else {
            self.y.abs()
        };
        if self.z.abs() > d {
            d = self.z.abs();
        }
        d
    }

    /// Smallest absolute coordinate (`GetMinDimension`).
    #[must_use]
    pub fn min_dimension(self) -> f64 {
        let mut d = if self.x.abs() < self.y.abs() {
            self.x.abs()
        } else {
            self.y.abs()
        };
        if self.z.abs() < d {
            d = self.z.abs();
        }
        d
    }

    /// True when `self` and `o` are parallel or anti-parallel within `max_angle` radians
    /// (`IsParallelTo`, whose tolerance is in degrees). Zero-length vectors are parallel to
    /// nothing.
    #[must_use]
    pub fn is_parallel_to(self, o: Self, max_angle: f64) -> bool {
        self.alignment(o, max_angle) != Alignment::Neither
    }

    /// How `self` and `o` lie: [`Alignment::Same`] or [`Alignment::Opposite`] when they are
    /// parallel within `max_angle` radians, as their angle is at most or more than a right
    /// angle; [`Alignment::Neither`] otherwise, including an undefined direction
    /// (`IsParallelTo` with its anti-parallel out-flag).
    #[must_use]
    pub fn alignment(self, o: Self, max_angle: f64) -> Alignment {
        match self.angle_off_line(o) {
            Some((ang, opposite)) if ang < max_angle => {
                if opposite {
                    Alignment::Opposite
                } else {
                    Alignment::Same
                }
            }
            _ => Alignment::Neither,
        }
    }

    /// The angle between the lines of `self` and `o`, in `[0, PI/2]`, and whether they point
    /// more than a right angle apart; `None` when either direction is undefined.
    fn angle_off_line(self, o: Self) -> Option<(f64, bool)> {
        let ang = self.angle_between(o).ok()?;
        Some(if ang > PI / 2.0 {
            (PI - ang, true)
        } else {
            (ang, false)
        })
    }

    /// Not upstream: this direction, reversed when it points more than a right angle away from
    /// `like` (by their angle, as [`Vec3::alignment`] reads it): a line's direction given the sense
    /// of another, as a turn about an edge found again keeps the sense it was picked with.
    /// `None` when either has zero length or a coordinate that is not finite. The two are
    /// compared scaled by their largest coordinate, so a vector whose squared length overflows
    /// still has its sense.
    #[must_use]
    pub fn with_sense_of(self, like: Self) -> Option<Self> {
        if !self.is_finite() || !like.is_finite() {
            return None;
        }
        if self.length_squared() <= EFF_ZERO_SQ || like.length_squared() <= EFF_ZERO_SQ {
            return None;
        }
        let scaled = |v: Self| v * (1.0 / v.x.abs().max(v.y.abs()).max(v.z.abs()));
        let (_, opposite) = scaled(self).angle_off_line(scaled(like))?;
        Some(if opposite { -self } else { self })
    }

    /// True when `self` and `o` are perpendicular within `max_angle` radians
    /// (`IsPerpendicularTo`, whose tolerance is in degrees). Undefined directions are
    /// perpendicular to nothing.
    #[must_use]
    pub fn is_perpendicular_to(self, o: Self, max_angle: f64) -> bool {
        self.angle_between(o)
            .is_ok_and(|ang| (ang - PI / 2.0).abs() < max_angle)
    }

    /// Whether `self` and `o` run parallel, either way along, to within `max_angle` radians, an
    /// angle of exactly `max_angle` included (not upstream; [`Vec3::is_parallel_to`] leaves it
    /// out). A vector with no length, or a number that is not finite, is parallel to nothing.
    #[must_use]
    pub fn is_parallel_within(self, o: Self, max_angle: f64) -> bool {
        self.angle_between(o)
            .is_ok_and(|a| a <= max_angle || a >= PI - max_angle)
    }

    /// Whether `self` is parallel (either way along) or square to at least one of `normals`, to
    /// within `max_angle` radians, an angle of exactly `max_angle` included (not upstream;
    /// [`Vec3::is_parallel_to`] and [`Vec3::is_perpendicular_to`] leave it out). `false` for no
    /// normals; a vector with no length, or a number that is not finite, is neither to anything.
    #[must_use]
    pub fn square_or_parallel_to_any(self, normals: &[Self], max_angle: f64) -> bool {
        let square = |n: Self| {
            self.angle_between(n)
                .is_ok_and(|a| (a - PI / 2.0).abs() <= max_angle)
        };
        normals
            .iter()
            .any(|&n| self.is_parallel_within(n, max_angle) || square(n))
    }

    /// The vector projected along the unit `plane_normal` onto the plane
    /// (`ProjectToPlane`).
    #[must_use]
    pub fn project_to_plane(self, plane_normal: Self) -> Self {
        self - plane_normal * self.dot(plane_normal)
    }

    /// The vector rotated about the unit `rotate_axis` into the plane spanned by
    /// `rotate_axis` and the unit `x_axis` (`RotateProjectToPlane`).
    #[must_use]
    pub fn rotate_project_to_plane(self, rotate_axis: Self, x_axis: Self) -> Self {
        rotate_axis * self.dot(rotate_axis) + x_axis * self.dot(x_axis)
    }

    /// The vector based at `base_point`, projected towards `eye_point` onto the
    /// viewing plane (`plane_point`, unit `plane_normal`)
    /// (`PerspectiveProjectToPlane`).
    #[must_use]
    pub fn perspective_project_to_plane(
        self,
        base_point: Point3,
        plane_point: Point3,
        plane_normal: Self,
        eye_point: Point3,
    ) -> Self {
        let eye_plane_diff = plane_point - eye_point;
        let eye_point_diff = base_point - eye_point;
        let eye_vec_diff = base_point + self - eye_point;
        eye_vec_diff * (eye_plane_diff.dot(plane_normal) / eye_vec_diff.dot(plane_normal))
            - eye_point_diff * (eye_plane_diff.dot(plane_normal) / eye_point_diff.dot(plane_normal))
    }

    /// Component-wise product (`Multiply`).
    #[must_use]
    pub fn multiply(self, o: Self) -> Self {
        Self::new(self.x * o.x, self.y * o.y, self.z * o.z)
    }

    /// Derivative of `self × other` given the derivatives of both vectors
    /// (`DerivativeOfCrossProduct`).
    #[must_use]
    pub fn derivative_of_cross_product(
        self,
        other: Self,
        self_prime: Self,
        other_prime: Self,
    ) -> Self {
        let (a, b, da, db) = (self, other, self_prime, other_prime);
        Self::new(
            da.y * b.z + a.y * db.z - (da.z * b.y + a.z * db.y),
            da.z * b.x + a.z * db.x - (da.x * b.z + a.x * db.z),
            da.x * b.y + a.x * db.y - (da.y * b.x + a.y * db.x),
        )
    }

    /// Solves `self.x*t + self.y*u = self.z`, `o.x*t + o.y*u = o.z` for `(t, u)`
    /// (`SolveTwoLinearEquations`).
    ///
    /// # Errors
    ///
    /// `SM_ERR` ([`NumFailure`](crate::error::NumFailure)) when the system is (numerically) singular.
    pub fn solve_two_linear_equations(self, o: Self) -> Result<Point2> {
        let (x, y, z) = (self.x, self.y, self.z);
        let denom = (o.y * x) - (o.x * y);
        if denom.abs() >= EFF_ZERO_SQ {
            let u = (o.z * x - o.x * z) / denom;
            if (x >= EFF_ZERO_SQ || x <= -EFF_ZERO_SQ) && x.abs() > o.x.abs() {
                return Ok(Point2::new((z - y * u) / x, u));
            } else if o.x.abs() >= EFF_ZERO_SQ {
                return Ok(Point2::new((o.z - o.y * u) / o.x, u));
            }
        }
        Err(NumError::failed(
            "geom::vector3d::Vec3::solve_two_linear_equations",
            NumFailure::Singular { measure: denom },
        ))
    }

    /// Upstream's tolerant equality (`operator==`): the L1 distance is below
    /// `EFF_ZERO * (1 + self.max_dimension())`. Not symmetric in general.
    #[must_use]
    pub fn approx_eq(self, o: Self) -> bool {
        let scaled_zero = EFF_ZERO * (1.0 + self.max_dimension());
        let dist = (self.x - o.x).abs() + (self.y - o.y).abs() + (self.z - o.z).abs();
        dist < scaled_zero
    }

    /// True when `self` lies in the sector swept from `bound1` towards `binormal1` up
    /// to `bound2`, or on either bound (`IsInsideSector`). All vectors are assumed
    /// coplanar; three vectors in essentially the same direction count as inside.
    ///
    /// The sector's normal is the cross product of `bound1` and `binormal1`. One shorter than 1e-12
    /// counts as none, and the Z axis is used in its place, so the answer can then differ from the
    /// mathematical sector's.
    #[must_use]
    pub fn is_inside_sector(self, bound1: Self, binormal1: Self, bound2: Self) -> bool {
        // A zero projection short-circuits the turn before it sees the other vector.
        if !self.is_finite() || !bound1.is_finite() || !binormal1.is_finite() || !bound2.is_finite()
        {
            return false;
        }
        // SE(sNorm.Unitize()): a zero normal becomes (0,0,1).
        let across = bound1.cross_direction(binormal1);
        let norm = if across.length_squared().is_finite() {
            across.unit_or_z()
        } else {
            across
                .length_and_unit()
                .map_or(Self::Z, |(_, unit)| unit.into())
        };
        // A failed projection is not a turn onto the first boundary.
        let Ok(mut sector_angle) = norm.ccw_angle_between(bound1, bound2) else {
            return false;
        };
        let Ok(mut this_angle) = norm.ccw_angle_between(bound1, self) else {
            return false;
        };

        // CCWAngleBetween() returns [-PI,PI], we need [0,2PI]
        if sector_angle < 0.0 {
            sector_angle += 2.0 * PI;
        }
        if this_angle < -EFF_ZERO {
            this_angle += 2.0 * PI;
        }

        // Angles near 0 and near 2*PI are the same direction: call that inside.
        if (this_angle - sector_angle).abs() >= 2.0 * PI - EFF_ZERO {
            return true;
        }

        this_angle > -EFF_ZERO && this_angle < sector_angle + EFF_ZERO
    }

    /// An orthonormal frame `[x, y, z]` with `x` along `self` (`MakeUnitOrthoVectors`).
    ///
    /// `y` lies in the plane of `self` and `y_reference` (on its side) when that is
    /// given, has a direction and is not parallel to `self` (the cross product of the two
    /// unit vectors has length); otherwise `y` is chosen arbitrarily (perpendicular to `x`,
    /// trying `(0,1,0)` then `(0,0,1)`). `z = x × y`, all three square within a few
    /// roundings however near `y_reference` is to `self`'s line.
    ///
    /// # Errors
    ///
    /// [`NumError::InvalidInput`] when `self` has no direction ([`Vec3::normalized`] is
    /// `None`). Upstream also fails, with `SM_ERR`, for a finite `self` whose squared length
    /// overflows; here that has its direction. Upstream crosses with `y_reference` as
    /// given, so one too long passes for parallel (its cross product overflows) and one
    /// too short for parallel too; here only its direction counts.
    pub fn make_unit_ortho_vectors(self, y_reference: Option<Self>) -> Result<[UnitVec3; 3]> {
        let x_axis = self.normalized().ok_or(NumError::InvalidInput {
            operation: "geom::vector3d::Vec3::make_unit_ortho_vectors",
            reason: Invalid::NoDirection,
        })?;
        let frame = |z_axis: UnitVec3| {
            let y_axis = UnitVec3(z_axis.cross(*x_axis).unit_or_z());
            let z_axis = if z_axis.is_square_to(x_axis) {
                z_axis
            } else {
                x_axis.cross_square(y_axis)
            };
            [x_axis, y_axis, z_axis]
        };
        if let Some(z_axis) = y_reference
            .and_then(Self::normalized)
            .map(|y_ref| x_axis.cross(*y_ref))
            .filter(|z_axis| z_axis.length_squared() > EFF_ZERO_SQ)
            .and_then(Self::normalized)
        {
            return Ok(frame(z_axis));
        }
        // If made it to here choose arbitrary axis. A unit `x` is square to `(0,1,0)` or
        // `(0,0,1)` within rounding, so one of the two crosses has length.
        let mut z_axis = x_axis.cross(Self::Y);
        if z_axis.length_squared() < EFF_ZERO_SQ {
            z_axis = x_axis.cross(Self::Z);
        }
        Ok(frame(UnitVec3(z_axis.unit_or_z())))
    }

    /// The first two axes of [`Vec3::make_unit_ortho_vectors`] without its arbitrary choice:
    /// `None` when `self` or `y_reference` has no direction or the two are parallel.
    pub(crate) fn unit_ortho_toward(self, y_reference: Self) -> Option<[UnitVec3; 2]> {
        let x_axis = self.normalized()?;
        let z_axis = Some(x_axis.cross(*y_reference.normalized()?))
            .filter(|z_axis| z_axis.length_squared() > EFF_ZERO_SQ)
            .and_then(Self::normalized)?;
        let y_axis = UnitVec3(z_axis.cross(*x_axis).unit_or_z());
        Some([x_axis, y_axis])
    }

    /// The vector rotated by `ang_rad` about `axis`, right-handed (`RotateVecAboutAxis`).
    /// A vector whose part square to `axis` is shorter than [`EFF_ZERO`] comes back unchanged.
    #[must_use]
    pub fn rotate_vec_about_axis(self, axis: UnitVec3, ang_rad: f64) -> Self {
        let cos = crate::fmath::cos(ang_rad);
        let sin = crate::fmath::sin(ang_rad);

        // a stored unit vector may be some roundings off unit length
        let z = axis.unitize_nonzero(axis.length_squared());

        // Get the component perp to the rotation axis
        let dot = self.dot(z);
        let mut x = self - dot * z;
        let x_len = x.length();
        if x_len < EFF_ZERO {
            return self;
        }
        x /= x_len;

        // get component perp to rotate and x axes
        let y = z.cross(x);

        x_len * cos * x + x_len * sin * y + dot * z
    }

    /// Derivative of the unit vector `self/|self|` given `d1 = self'`
    /// (`UnitizedDerivative`). For a zero-length `self`, returns `d1`.
    #[must_use]
    pub fn unitized_derivative(self, d1: Self) -> Self {
        let mag = self.length();
        if mag < EFF_ZERO {
            return d1;
        }
        let unit = self / mag;
        let mag_t = unit.dot(d1);
        let mut unit_t = d1 - mag_t * unit;
        unit_t /= mag;
        unit_t
    }

    /// First two derivatives of the unit vector `self/|self|` given `d1 = self'` and
    /// `d2 = self''` (`UnitizedDerivative2`).
    ///
    /// # Errors
    ///
    /// Upstream's `SM_ERR` for a zero-length `self`; the error carries `[d1, d2]`,
    /// the values upstream writes to its outputs in that case.
    pub fn unitized_derivative2(
        self,
        d1: Self,
        d2: Self,
    ) -> core::result::Result<[Self; 2], [Self; 2]> {
        let mag = self.length();
        if mag < EFF_ZERO {
            return Err([d1, d2]);
        }

        // 1st derivative
        let unit = self / mag;
        let mag_t = unit.dot(d1);
        let mut unit_t = d1 - mag_t * unit;
        unit_t /= mag;

        // 2nd derivative
        let mag_tt = unit_t.dot(d1) + unit.dot(d2);
        let mut unit_tt = d2 - 2.0 * mag_t * unit_t - mag_tt * unit;
        unit_tt /= mag;

        Ok([unit_t, unit_tt])
    }

    /// First three derivatives of the unit vector `self/|self|` given `d1 = self'`,
    /// `d2 = self''` and `d3 = self'''` (`UnitizedDerivative3`).
    ///
    /// # Errors
    ///
    /// Upstream's `SM_ERR` for a zero-length `self`; the error carries `[d1, d2, d3]`,
    /// the values upstream writes to its outputs in that case.
    pub fn unitized_derivative3(
        self,
        d1: Self,
        d2: Self,
        d3: Self,
    ) -> core::result::Result<[Self; 3], [Self; 3]> {
        let mag = self.length();
        if mag < EFF_ZERO {
            return Err([d1, d2, d3]);
        }

        let unit = self / mag;
        let mag_t = unit.dot(d1);
        let mut unit_t = d1 - mag_t * unit;
        unit_t /= mag;

        // 2nd deriv:
        let mag_tt = unit_t.dot(d1) + unit.dot(d2);
        let mut unit_tt = d2 - 2.0 * mag_t * unit_t - mag_tt * unit;
        unit_tt /= mag;

        // 3rd deriv:
        let mag_ttt = unit_tt.dot(d1) + 2.0 * unit_t.dot(d2) + unit.dot(d3);
        let mut unit_ttt = d3 - 3.0 * mag_t * unit_tt - 3.0 * mag_tt * unit_t - mag_ttt * unit;
        unit_ttt /= mag;

        Ok([unit_t, unit_tt, unit_ttt])
    }

    /// Angle between two vectors in radians, in `[0, PI]` (`AngleBetween`).
    ///
    /// Uses `acos` of the normalised dot product when its square is below `0.81`,
    /// else `asin` of the normalised cross product (more accurate near `0` and `PI`).
    ///
    /// # Errors
    ///
    /// [`NumError::InvalidInput`] for a non-finite component or either squared
    /// length within the scaled zero (`SM_IS_ZERO_SQUARED`).
    pub fn angle_between(self, o: Self) -> Result<f64> {
        self.angle_between_for(o, "geom::vector3d::Vec3::angle_between")
    }

    /// The plane uses the same products at z = 0, with its own error location.
    pub(crate) fn angle_between_for(self, o: Self, operation: &'static str) -> Result<f64> {
        // The squares and products of two vectors whose squared lengths are below 2^500 fit.
        const PLAIN: f64 = f64::from_bits((1023 + 500) << 52);
        let squares = (self.length_squared(), o.length_squared());
        // perf: ordinary vectors are told by their squares alone, and keep their products as they
        // are (a component that is not finite leaves a square that is not in the range)
        let plain = |square: f64| EFF_ZERO_SQ < square && square < PLAIN;
        if plain(squares.0) && plain(squares.1) {
            return Ok(self.angle_of_products(o, squares));
        }
        self.angle_at_any_size(o, operation)
    }

    /// [`Self::angle_between_for`] where a square may leave the range, or a vector have no
    /// direction.
    #[cold]
    #[inline(never)]
    fn angle_at_any_size(self, o: Self, operation: &'static str) -> Result<f64> {
        // |dot| and |cross| are at most 3ab, and (3 · 2^510)² fits.
        const LIMIT: f64 = f64::from_bits((1023 + 510) << 52);
        if !self.is_finite() || !o.is_finite() {
            return Err(NumError::invalid_input(operation, Invalid::NotFinite));
        }
        let (a, b) = (self.max_dimension(), o.max_dimension());
        // Test the original lengths. A single component above the threshold
        // settles this without squaring a possibly enormous vector.
        if (a <= EFF_ZERO && tol::is_zero_squared(self.length_squared()))
            || (b <= EFF_ZERO && tol::is_zero_squared(o.length_squared()))
        {
            return Err(NumError::invalid_input(operation, Invalid::ZeroLength));
        }
        // Keep both squared lengths and the squared products in range.
        // Leave ordinary products in their old order.
        let (u, v) = if a > LIMIT || b > LIMIT || a * b > LIMIT {
            (
                self * crate::dense::unit_scale(a),
                o * crate::dense::unit_scale(b),
            )
        } else {
            (self, o)
        };
        Ok(u.angle_of_products(v, (u.length_squared(), v.length_squared())))
    }

    /// The angle to `o`, the two squared lengths given, which with the products are in range.
    #[inline]
    fn angle_of_products(self, o: Self, (v1_len_sq, v2_len_sq): (f64, f64)) -> f64 {
        let dot_prep = self.dot(o);
        let dot_sign = if dot_prep < 0.0 { -1.0 } else { 1.0 };
        let dot_squared = (dot_prep * dot_prep) / v1_len_sq / v2_len_sq;
        let dot = dot_sign * sqrt(dot_squared);

        if dot_squared < 0.81 {
            return acos(dot);
        }
        let crs = self.cross(o);
        let crs_norm = crs.length_squared();
        let first = crs_norm / v1_len_sq;
        let squared = first / v2_len_sq;
        let mag = if crs_norm < f64::MIN_POSITIVE
            || first < f64::MIN_POSITIVE
            || squared < f64::MIN_POSITIVE
        {
            // perf: parallel vectors, about as long as a unit one or longer: no product of theirs
            // is lost below the range
            if crs == Self::ZERO && v1_len_sq > 0.25 && v2_len_sq > 0.25 {
                0.0
            } else {
                self.tiny_sine(o)
            }
        } else {
            sqrt(squared)
        };
        if dot < 0.0 { PI - asin(mag) } else { asin(mag) }
    }

    /// The sine of the angle to `o` where its square is below the range: a tiny sine can be
    /// representable even when its square is not. Both factors are brought near one before the
    /// cross is formed again.
    #[cold]
    #[inline(never)]
    fn tiny_sine(self, o: Self) -> f64 {
        let u = self * crate::dense::unit_scale(self.max_dimension());
        let v = o * crate::dense::unit_scale(o.max_dimension());
        let c = u.cross(v);
        crate::fmath::hypot(crate::fmath::hypot(c.x, c.y), c.z) / u.length() / v.length()
    }

    /// Signed angle in radians about the unit normal `self`, from unit `start` to unit `end`.
    /// The directions must be perpendicular to the normal, within `1e-9` for rounding.
    /// They are not renormalised. A half turn with a triple product below `1e-12` in
    /// magnitude always chooses positive `PI`, including a negative rounded zero.
    ///
    /// # Errors
    /// [`NumError::InvalidInput`] for non-finite, non-unit or non-perpendicular directions.
    pub fn signed_unit_angle(self, start: Self, end: Self) -> Result<f64> {
        if ![self, start, end]
            .iter()
            .all(|v| (v.length_squared() - 1.0).abs() <= 1e-9)
            || self.dot(start).abs() > 1e-9
            || self.dot(end).abs() > 1e-9
        {
            return Err(NumError::InvalidInput {
                operation: "geom::vector3d::Vec3::signed_unit_angle",
                reason: Invalid::NotPerpendicular,
            });
        }
        let sin = self.dot(start.cross(end));
        let cos = start.dot(end).clamp(-1.0, 1.0);
        Ok(if cos < 0.0 && sin.abs() < 1e-12 {
            PI
        } else {
            crate::fmath::atan2(sin, cos)
        })
    }

    /// Counter-clockwise angle in radians, in `[-PI, PI]`, from `start` to `end`
    /// after projecting both into the plane normal to `self` (`CCWAngleBetween`).
    /// Returns `0` when either vector is parallel to `self`. The vectors can be of any finite
    /// size.
    ///
    /// # Errors
    ///
    /// [`NumError::InvalidInput`] for a vector that is not finite, whatever the other two are.
    pub fn ccw_angle_between(self, start: Self, end: Self) -> Result<f64> {
        const SHORT: f64 = 100.0 * EFF_ZERO_SQ;
        // A product that rounds to nothing below the range counts for no more than 2^-175 in a
        // part, after an axis up to this one.
        const LONG_AXIS: f64 = f64::from_bits((1023 + 900) << 52);
        let across = |v: Self| self.cross(v).cross(self);
        let (start_proj, end_proj) = (across(start), across(end));
        let squares = (start_proj.length_squared(), end_proj.length_squared());
        let plain = |square: f64| square >= SHORT && crate::dense::in_plain_range(square);
        // perf: a component that is not finite makes the square so, so the inputs are not looked at
        let long_axis = self.max_dimension() >= LONG_AXIS;
        let mut proj_ang = if plain(squares.0) && plain(squares.1) && !long_axis {
            start_proj.angle_of_products(end_proj, squares)
        } else {
            if !(self.is_finite() && start.is_finite() && end.is_finite()) {
                return Err(NumError::InvalidInput {
                    operation: "geom::vector3d::Vec3::ccw_angle_between",
                    reason: Invalid::NotFinite,
                });
            }
            if long_axis || !start_proj.is_finite() || !end_proj.is_finite() {
                return Ok(self.exact_turn(start, end));
            }
            if squares.0 < SHORT || squares.1 < SHORT {
                return Ok(0.0);
            }
            start_proj.angle_between(end_proj)?
        };

        // The magnitude can survive a product that overflows or rounds to zero
        // here. Recover the sign of the same triple product in those cases.
        let sense = start_proj.cross(end_proj).dot(self);
        let clockwise = if !sense.is_finite() || (sense == 0.0 && proj_ang > 0.0 && proj_ang < PI) {
            crate::predicates::orient3d(
                start_proj.to_point(),
                end_proj.to_point(),
                self.to_point(),
                Point3::ORIGIN,
            )
            .is_lt()
        } else {
            sense < 0.0
        };
        if clockwise {
            proj_ang = -proj_ang;
        }
        Ok(proj_ang)
    }

    /// [`Self::ccw_angle_between`] for finite vectors, read once from exact products: no factor
    /// brings three vectors of any sizes into the range without losing a component that decides
    /// the turn, where larger products cancel.
    #[cold]
    #[inline(never)]
    fn exact_turn(self, start: Self, end: Self) -> f64 {
        use crate::expansion::{cross3, dot3, vec3};
        let (n, s, e) = (vec3(self), vec3(start), vec3(end));
        let (ns, ne) = (cross3(&n, &s), cross3(&n, &e));
        let square = dot3(&n, &n).approx();
        // the squared length of the part across the axis, in the vectors' own units
        let short = |c| dot3(c, c).approx().mul(square).round() < 100.0 * EFF_ZERO_SQ;
        if short(&ns) || short(&ne) {
            return 0.0;
        }
        // (n x s) x (n x e) = n (n . (s x e)), so both have the factor |n x s| |n x e|
        let sine = dot3(&n, &cross3(&s, &e)).approx().mul(square.sqrt());
        let (sine, cosine) = sine.together(dot3(&ns, &ne).approx());
        crate::fmath::atan2(sine, cosine)
    }

    /// The cross product of two finite vectors, or the multiple of it by a power of two that
    /// brings its largest component near `2^1000` where it is longer than that and a product or a
    /// difference leaves the range. Exact but for the last rounding there.
    fn cross_direction(self, o: Self) -> Self {
        let c = self.cross(o);
        if c.is_finite() {
            c
        } else {
            crate::expansion::rounded3(&crate::expansion::cross3(
                &crate::expansion::vec3(self),
                &crate::expansion::vec3(o),
            ))
        }
    }

    /// The turn about unit axis `self` that brings `normal` square to `line`, folded into
    /// (-PI/2, PI/2]: the nearer of the two answers PI apart. `normal` and `line` act through
    /// their projections on the plane square to the axis.
    ///
    /// # Errors
    ///
    /// [`NumError::InvalidInput`] for a non-finite vector, or a `normal` or `line` along
    /// the axis (it has no direction square to it).
    pub fn square_turn(self, normal: Self, line: Self) -> Result<f64> {
        if !(self.is_finite() && normal.is_finite() && line.is_finite()) {
            return Err(NumError::InvalidInput {
                operation: "geom::vector3d::Vec3::square_turn",
                reason: Invalid::NotFinite,
            });
        }
        // Only their directions count: scaled to a largest component of 1, so squaring a huge
        // (or tiny) finite vector can't overflow (or underflow) on the way.
        let scaled = |v: Self| {
            let m = v.x.abs().max(v.y.abs()).max(v.z.abs());
            if m > 0.0 { v / m } else { v }
        };
        // Where that takes a component below the range, the vector as it is, or longer.
        let whole = |v: Self, scaled: Self| {
            let lost = |v: f64, s: f64| v != 0.0 && s.abs() < f64::MIN_POSITIVE;
            if lost(v.x, scaled.x) || lost(v.y, scaled.y) || lost(v.z, scaled.z) {
                // its largest component is at least 2^-52
                if v.max_dimension() < 1.0 {
                    v * (1_u64 << 52) as f64
                } else {
                    v
                }
            } else {
                scaled
            }
        };
        let (short_normal, short_line) = (scaled(normal), scaled(line));
        let (normal, line) = (whole(normal, short_normal), whole(line, short_line));
        let target = self.cross_direction(line);
        if self.cross(short_normal).length_squared() < 100.0 * EFF_ZERO_SQ
            || self.cross(short_line).length_squared() < 100.0 * EFF_ZERO_SQ
        {
            return Err(NumError::InvalidInput {
                operation: "geom::vector3d::Vec3::square_turn",
                reason: Invalid::AlongAxis,
            });
        }
        let turn = self.ccw_angle_between(normal, target)?;
        Ok(if turn > PI / 2.0 {
            turn - PI
        } else if turn <= -PI / 2.0 {
            turn + PI
        } else {
            turn
        })
    }

    /// True when `self` and `end_vec` both lie along the segment `start_pnt`..`end_pnt`
    /// (either sense), or the segment is degenerate (`IsColinearWith`).
    #[must_use]
    pub fn is_colinear_with(self, end_vec: Self, start_pnt: Point3, end_pnt: Point3) -> bool {
        let vec = end_pnt - start_pnt;
        if vec.length_squared() < EFF_ZERO_SQ {
            return true;
        }
        let vec = vec.unit_or_z();
        let dir1 = self.unit_or_z();
        let dir2 = end_vec.unit_or_z();

        1.0 - vec.dot(dir1).abs() < EFF_ZERO && 1.0 - vec.dot(dir2).abs() < EFF_ZERO
    }
}

impl<T: Copy> From<[T; 3]> for Vec3<T> {
    fn from(a: [T; 3]) -> Self {
        Self::from_array(a)
    }
}

impl<T: Copy> From<[T; 3]> for Point3<T> {
    fn from(a: [T; 3]) -> Self {
        Self::from_array(a)
    }
}

/// `SmVector3d(const SmVector2d&)`: `z = 0`.
impl From<Vec2> for Vec3 {
    fn from(v: Vec2) -> Self {
        Self::new(v.x, v.y, 0.0)
    }
}

/// The point of the plane `z = 0` with the same `x` and `y`.
impl From<Point2> for Point3 {
    fn from(p: Point2) -> Self {
        Self::new(p.x, p.y, 0.0)
    }
}

impl<T: Neg<Output = T>> Neg for Vec3<T> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.x, -self.y, -self.z)
    }
}

impl<T: Add<Output = T>> Add for Vec3<T> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }
}

impl<T: Sub<Output = T>> Sub for Vec3<T> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Self::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }
}

impl<T: Copy + Mul<Output = T>> Mul<T> for Vec3<T> {
    type Output = Self;
    fn mul(self, d: T) -> Self {
        Self::new(self.x * d, self.y * d, self.z * d)
    }
}

impl Mul<Vec3> for f64 {
    type Output = Vec3;
    fn mul(self, v: Vec3) -> Vec3 {
        Vec3::new(v.x * self, v.y * self, v.z * self)
    }
}

/// `operator/(v, d)`: plain component division (no guard against tiny `d`).
impl<T: Copy + Div<Output = T>> Div<T> for Vec3<T> {
    type Output = Self;
    fn div(self, d: T) -> Self {
        Self::new(self.x / d, self.y / d, self.z / d)
    }
}

impl<T: AddAssign> AddAssign for Vec3<T> {
    fn add_assign(&mut self, o: Self) {
        self.x += o.x;
        self.y += o.y;
        self.z += o.z;
    }
}

impl<T: SubAssign> SubAssign for Vec3<T> {
    fn sub_assign(&mut self, o: Self) {
        self.x -= o.x;
        self.y -= o.y;
        self.z -= o.z;
    }
}

impl<T: Copy + MulAssign> MulAssign<T> for Vec3<T> {
    fn mul_assign(&mut self, d: T) {
        self.x *= d;
        self.y *= d;
        self.z *= d;
    }
}

/// `operator/=(d)`: leaves the vector unchanged when `|d| <= EFF_ZERO * |c|` for
/// every component `c` (so also for `0 / 0`), else divides.
impl DivAssign<f64> for Vec3 {
    fn div_assign(&mut self, d: f64) {
        let denom_chk = d.abs();
        if denom_chk <= EFF_ZERO * self.x.abs()
            && denom_chk <= EFF_ZERO * self.y.abs()
            && denom_chk <= EFF_ZERO * self.z.abs()
        {
            return;
        }
        self.x /= d;
        self.y /= d;
        self.z /= d;
    }
}

/// A point moved by a displacement.
impl<T: Add<Output = T>> Add<Vec3<T>> for Point3<T> {
    type Output = Self;
    fn add(self, v: Vec3<T>) -> Self {
        Self::new(self.x + v.x, self.y + v.y, self.z + v.z)
    }
}

/// A point moved back by a displacement.
impl<T: Sub<Output = T>> Sub<Vec3<T>> for Point3<T> {
    type Output = Self;
    fn sub(self, v: Vec3<T>) -> Self {
        Self::new(self.x - v.x, self.y - v.y, self.z - v.z)
    }
}

/// The displacement from `o` to `self`.
impl<T: Sub<Output = T>> Sub for Point3<T> {
    type Output = Vec3<T>;
    fn sub(self, o: Self) -> Vec3<T> {
        Vec3::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }
}

impl<T: AddAssign> AddAssign<Vec3<T>> for Point3<T> {
    fn add_assign(&mut self, v: Vec3<T>) {
        self.x += v.x;
        self.y += v.y;
        self.z += v.z;
    }
}

impl<T: SubAssign> SubAssign<Vec3<T>> for Point3<T> {
    fn sub_assign(&mut self, v: Vec3<T>) {
        self.x -= v.x;
        self.y -= v.y;
        self.z -= v.z;
    }
}

/// A point moved along a direction by its unit length.
impl Add<UnitVec3> for Point3 {
    type Output = Self;
    fn add(self, u: UnitVec3) -> Self {
        self + u.0
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_failed_angle_cannot_establish_alignment_or_sector_membership() {
        for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let bad = Vec3::new(x, 0.0, 0.0);
            for (a, b) in [(bad, Vec3::Y), (Vec3::Y, bad)] {
                assert_eq!(a.alignment(b, 0.1), Alignment::Neither);
                assert!(!a.is_parallel_to(b, 0.1));
                assert!(!a.is_perpendicular_to(b, PI));
            }
            assert!(!bad.is_inside_sector(Vec3::X, Vec3::Y, Vec3::Y));
            assert!(!Vec3::X.is_inside_sector(Vec3::X, Vec3::Y, bad));
            assert!(!bad.is_inside_sector(Vec3::Z, Vec3::Z, Vec3::X));
            assert!(!Vec3::X.is_inside_sector(bad, Vec3::Z, Vec3::X));
            assert!(!Vec3::X.is_inside_sector(Vec3::Z, bad, Vec3::X));
            assert!(!Vec3::X.is_inside_sector(Vec3::Z, Vec3::Z, bad));
        }
        assert!(Vec3::X.is_inside_sector(Vec3::Z, Vec3::Z, Vec3::X));
        assert_eq!(Vec3::Z.ccw_angle_between(Vec3::Z, Vec3::X).unwrap(), 0.0);
    }

    /// `2^k`, a normal double.
    fn p2(k: i32) -> f64 {
        f64::from_bits(((1023 + k) as u64) << 52)
    }

    /// Components that a factor of 2^-500 leaves, from 2^-575 on rounds away, and the smallest.
    fn tiny_components() -> [f64; 6] {
        [
            1.0,
            p2(-574),
            p2(-575),
            p2(-600),
            f64::MIN_POSITIVE,
            f64::from_bits(1),
        ]
    }

    /// A turn is told by the directions, whatever the sizes: the projections across the axis left
    /// the range from an axis of about 1e154 on, and at a unit axis beside vectors near the largest.
    #[test]
    fn a_turn_is_told_at_any_finite_size() {
        let half = PI / 2.0;
        let turn = |n: Vec3, a, b| n.ccw_angle_between(a, b).unwrap();
        for s in [1.0, 1e150, 1e200, 1e300, f64::MAX] {
            for l in [1.0, 1e-3, 1e200, f64::MAX] {
                let (x, y) = (Vec3::X * l, Vec3::Y * l);
                let up = Vec3::Z * s;
                assert_eq!(turn(up, x, y), half, "{s} {l}");
                assert_eq!(turn(up, y, x), -half, "{s} {l}");
                assert_eq!(turn(-up, x, y), -half, "{s} {l}");
                assert_eq!(up.square_turn(x, x).unwrap(), half, "{s} {l}");
                assert_eq!(up.square_turn(x, y).unwrap(), 0.0, "{s} {l}");
                // along the axis there is no turn, however long the two are
                assert_eq!(turn(up, up, y), 0.0, "{s} {l}");
            }
        }
        let n = Vec3::new(0.5_f64.sqrt(), 0.5_f64.sqrt(), 0.0);
        for s in [1.0, 1e200, f64::MAX] {
            let (a, b) = (Vec3::new(s, -s, 0.0), Vec3::new(0.0, 0.0, s));
            for (got, want) in [
                (turn(n, a, b), -half),
                (turn(n, b, a), half),
                (turn(-n, a, b), half),
            ] {
                assert!((got - want).abs() < 1e-15, "{s}: {got} for {want}");
            }
        }
        let n = Vec3::new(f64::MAX, f64::MAX, 0.0);
        assert_eq!(turn(n, n, Vec3::Z), 0.0);
        assert_eq!(turn(n, Vec3::Z, n), 0.0);
        // almost along the axis, but long across it, and beside components far smaller
        let n = Vec3::new(-1e300, -2.5, 0.0);
        assert_eq!(turn(n, Vec3::X * 1e-9, Vec3::new(-1e300, 3.0, 0.0)), PI);
        assert_eq!(
            turn(Vec3::new(0.0, -f64::MAX, 1000.0), Vec3::Y, Vec3::X),
            -half
        );
        let quarter = turn(
            Vec3::new(1e300, 1.0, 1e-12),
            Vec3::X,
            Vec3::new(1e300, 1.0, 1.0),
        );
        assert!((quarter + half).abs() < 1e-11, "{quarter}");
        // The only component across the axis is far smaller than the others, whose products are
        // past the range and cancel. No one factor for a vector keeps both.
        let h = p2(1000);
        let n = Vec3::new(h, h, 0.0);
        for s in tiny_components() {
            let a = Vec3::new(h, h, s);
            assert_eq!(turn(n, a, Vec3::Y), -half, "{s:e}");
            assert_eq!(turn(n, Vec3::Y, a), half, "{s:e}");
            assert_eq!(turn(-n, a, Vec3::Y), half, "{s:e}");
            assert_eq!(turn(n, Vec3::new(h, h, -s), Vec3::Y), half, "{s:e}");
        }
        // too short across the axis in the vectors' own units, also after a product that overflows
        let n = Vec3::new(2.0, 2.0, 0.0);
        let far = p2(1023);
        assert_eq!(turn(n, Vec3::new(far, far, 1e-300), Vec3::Y), 0.0);
        assert_eq!(turn(n, Vec3::new(far, far, 1e-11), Vec3::Y), -half);
        assert_eq!(turn(Vec3::Z, Vec3::X * 0.9e-11, Vec3::Y), 0.0);
        assert_eq!(turn(Vec3::Z, Vec3::X * 1.1e-11, Vec3::Y), half);
        assert_eq!(turn(Vec3::Z * 1e-200, Vec3::X * 1e300, Vec3::Y), 0.0);
    }

    /// A vector that is not finite is refused, also beside one along the axis.
    #[test]
    fn a_turn_with_a_vector_not_finite_is_refused() {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for bad in [Vec3::X * bad, Vec3::new(1.0, bad, 0.0)] {
                for (n, a, b) in [
                    (Vec3::Z, Vec3::Z, bad),
                    (Vec3::Z, bad, Vec3::Z),
                    (Vec3::Z, Vec3::X, bad),
                    (bad, Vec3::X, Vec3::Y),
                    (bad, Vec3::ZERO, Vec3::ZERO),
                ] {
                    let e = n.ccw_angle_between(a, b).unwrap_err();
                    assert!(matches!(
                        e,
                        NumError::InvalidInput {
                            reason: Invalid::NotFinite,
                            ..
                        }
                    ));
                }
            }
        }
    }

    /// A sector of exactly 0 holds its one direction and no other; a quarter holds what is inside
    /// it. The same at sizes whose products leave the range.
    #[test]
    fn a_sector_of_zero_and_a_direction_inside_one() {
        let at = |x: f64, y: f64| Vec3::new(x, y, 0.0);
        for s in [1.0, 1e100, 1e200, 1e300] {
            let (x, y) = (Vec3::X * s, Vec3::Y * s);
            assert!(x.is_inside_sector(x, y, x), "{s}");
            for out in [at(1.0, 1.0), at(0.0, 1.0), at(-1.0, 0.0), at(1.0, -1.0)] {
                assert!(!(out * s).is_inside_sector(x, y, x), "{s} {out:?}");
            }
            for (v, inside) in [
                (at(1.0, 1.0), true),
                (at(1.0, 0.01), true),
                (at(0.01, 1.0), true),
                (at(-0.01, 1.0), false),
                (at(1.0, -0.01), false),
                (at(-1.0, -1.0), false),
            ] {
                assert_eq!((v * s).is_inside_sector(x, y, y), inside, "{s} {v:?}");
                // the other way round it is the rest of the turn
                assert_eq!((v * s).is_inside_sector(x, -y, y), !inside, "{s} {v:?}");
            }
        }
        // the two that give the normal are almost along one line, and it is long all the same
        let end = Vec3::new(1.0, 0.0, 1.0);
        for off in [3.0, 3e-10] {
            let (from, to) = (
                Vec3::new(0.0, -f64::MAX, off),
                Vec3::new(off, f64::MAX, 0.0),
            );
            assert!((end - Vec3::Y).is_inside_sector(from, to, end), "{off}");
            assert!(!(end + Vec3::Y).is_inside_sector(from, to, end), "{off}");
        }
        // the normal is told by a component far smaller than those whose products cancel
        let h = p2(1000);
        let from = Vec3::new(h, h, 0.0);
        for s in tiny_components() {
            let to = Vec3::new(h, h, s);
            let up = Vec3::new(1.0, 1.0, 1.0);
            let down = Vec3::new(1.0, 1.0, -1.0);
            assert!(up.is_inside_sector(from, to, Vec3::Z), "{s:e}");
            // with the least double the normal is 2^-74 long, which is none: it is Z then
            let none = s == f64::from_bits(1);
            assert_eq!(down.is_inside_sector(from, to, Vec3::Z), none, "{s:e}");
            assert!(down.is_inside_sector(from, -to, -Vec3::Z) || none, "{s:e}");
        }
    }

    #[test]
    fn a_recovered_projected_angle_keeps_its_orientation() {
        let a = Vec3::new(1e100, 1e100, 0.0);
        let b = Vec3::new(2e210, 1e210, 0.0);
        let angle = crate::fmath::atan2(1.0, 3.0);
        assert!((Vec3::Z.ccw_angle_between(a, b).unwrap() + angle).abs() <= 4.0 * f64::EPSILON);
        assert!((Vec3::Z.ccw_angle_between(b, a).unwrap() - angle).abs() <= 4.0 * f64::EPSILON);
        assert!(!b.is_inside_sector(a, Vec3::new(-1e-100, 1e-100, 0.0), Vec3::new(1.0, 2.0, 0.0)));

        let a = Vec3::new(1e-10, 0.0, 0.0);
        let b = Vec3::new(1e-10, -1e-314, 0.0);
        assert!(Vec3::Z.ccw_angle_between(a, b).unwrap() < 0.0);
        assert!(Vec3::Z.ccw_angle_between(b, a).unwrap() > 0.0);
    }

    #[test]
    fn ordinary_plane_and_space_angles_keep_both_original_rounding_paths() {
        // (3, 4) has squared length 25. For (-2, 1) the dot is -2,
        // and for ±(5, 6) the cross has magnitude 2. Divide in order.
        let a = Vec2::new(3.0, 4.0);
        let small = asin(sqrt(4.0 / 25.0 / 61.0));
        for (b, want) in [
            (Vec2::new(-2.0, 1.0), acos(-sqrt(4.0 / 25.0 / 5.0))),
            (Vec2::new(5.0, 6.0), small),
            (Vec2::new(-5.0, -6.0), PI - small),
        ] {
            assert_eq!(a.angle_between(b).unwrap().to_bits(), want.to_bits());
            let space = Vec3::from(a).angle_between(Vec3::from(b)).unwrap();
            assert_eq!(space.to_bits(), want.to_bits());
        }
    }

    #[test]
    fn angles_keep_their_quadrant_across_product_ranges() {
        // Keep the original division order even for ordinary, unequal lengths.
        let u = Vec3::new(1.0, 3.0, 5.0);
        let v = Vec3::new(-2.0, 7.0, 1.0);
        let ordinary = acos(sqrt(24.0 * 24.0 / 35.0 / 54.0));
        assert_eq!(u.angle_between(v).unwrap().to_bits(), ordinary.to_bits());
        // For a = (s, 0) and b = (s, s), dot² overflows at 2^256.
        let edge = f64::from_bits((1023 + 256) << 52);
        for (x, y) in [
            (1e77, 1e77),
            (edge.next_down(), edge.next_down()),
            (edge, edge),
            (edge.next_up(), edge.next_up()),
            (1e78, 1e78),
            (1e155, 1.0),
            (1.0, f64::MAX),
            (f64::MAX, f64::MAX),
        ] {
            let a = Vec2::new(x, 0.0);
            let b = Vec2::new(y, y);
            for (b, want) in [(b, PI / 4.0), (-b, 3.0 * PI / 4.0)] {
                let angle = a.angle_between(b).unwrap();
                assert!(
                    (angle - want).abs() <= 2.0 * f64::EPSILON,
                    "{x} {y} {angle}"
                );
                let space = Vec3::new(x, 0.0, 0.0).angle_between(Vec3::new(b.x, 0.0, b.y));
                assert_eq!(space.unwrap(), angle);
            }
        }
        let tiny = 1e-200;
        assert_eq!(
            Vec3::X.angle_between(Vec3::new(1.0, 0.0, tiny)).unwrap(),
            tiny
        );
        assert_eq!(Vec2::X.angle_between(Vec2::new(1.0, tiny)).unwrap(), tiny);
    }

    /// The short way for ordinary vectors ends at squared lengths of `2^500` and of the zero's square,
    /// and for parallel ones at a quarter: the angle is the same on both sides of each, and that
    /// of the same vectors a power of two longer.
    #[test]
    fn an_angle_is_the_same_on_both_sides_of_the_short_way() {
        let pow = |e: i32| f64::from_bits(((1023 + e) as u64) << 52);
        let one = Vec3::new(0.75, -0.5, 0.25);
        let near = Vec3::new(0.75, -0.5, 0.25 + 1e-9);
        for other in [one, -one, near, -near, Vec3::X, Vec3::new(0.5, 0.75, 0.001)] {
            let want = one.angle_between(other).unwrap();
            for i in [-38, -2, -1, 0, 1, 249, 250, 251, 505, 511, 900] {
                for j in [-38, -1, 0, 249, 250, 251, 511, 900] {
                    let got = (one * pow(i)).angle_between(other * pow(j)).unwrap();
                    assert_eq!(got.to_bits(), want.to_bits(), "{other:?} 2^{i} 2^{j}");
                }
            }
        }
        assert_eq!(one.angle_between(one).unwrap(), 0.0);
        assert_eq!(one.angle_between(-one).unwrap(), PI);
    }

    #[test]
    fn angles_check_the_unscaled_lengths_and_all_components() {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let u = Vec2::new(bad, 0.0);
            let v = Vec3::new(1.0, 0.0, bad);
            for result in [
                u.angle_between(Vec2::X),
                Vec2::X.angle_between(u),
                v.angle_between(Vec3::X),
                Vec3::X.angle_between(v),
            ] {
                assert!(matches!(
                    result,
                    Err(NumError::InvalidInput {
                        reason: Invalid::NotFinite,
                        ..
                    })
                ));
            }
        }
        let big = Vec3::Y * f64::MAX;
        for s in [EFF_ZERO.next_down(), EFF_ZERO] {
            assert!((Vec3::X * s).angle_between(big).is_err());
        }
        assert_eq!(
            (Vec3::X * EFF_ZERO.next_up()).angle_between(big).unwrap(),
            PI / 2.0
        );
    }

    #[test]
    fn signed_unit_angles_keep_orientation_and_choose_positive_half_turns() {
        for (normal, start, quarter) in [
            (Vec3::Z, Vec3::X, Vec3::Y),
            (Vec3::X, Vec3::Y, Vec3::Z),
            (Vec3::Y, Vec3::Z, Vec3::X),
            (Vec3::new(0.0, 0.6, 0.8), Vec3::X, Vec3::new(0.0, 0.8, -0.6)),
        ] {
            assert_eq!(normal.signed_unit_angle(start, start).unwrap(), 0.0);
            assert!((normal.signed_unit_angle(start, quarter).unwrap() - PI / 2.0).abs() < 1e-15);
            assert!((normal.signed_unit_angle(quarter, start).unwrap() + PI / 2.0).abs() < 1e-15);
            assert_eq!(normal.signed_unit_angle(start, -start).unwrap(), PI);
        }
        for tiny in [-5e-13, -0.0, 0.0, 5e-13] {
            assert_eq!(
                Vec3::Z
                    .signed_unit_angle(Vec3::X, Vec3::new(-1.0, tiny, 0.0))
                    .unwrap(),
                PI
            );
        }
        for tiny in [-2e-12_f64, 2e-12] {
            assert_eq!(
                Vec3::Z
                    .signed_unit_angle(Vec3::X, Vec3::new(-1.0, tiny, 0.0))
                    .unwrap(),
                crate::fmath::atan2(tiny, -1.0)
            );
        }
    }

    #[test]
    fn signed_unit_angles_refuse_invalid_frames_without_normalising_them() {
        for invalid in [
            Vec3::ZERO,
            Vec3::X * 2.0,
            Vec3::new(f64::NAN, 0.0, 0.0),
            Vec3::new(0.0, f64::INFINITY, 0.0),
            Vec3::new(1e300, 1e300, 0.0),
        ] {
            assert!(invalid.signed_unit_angle(Vec3::X, Vec3::Y).is_err());
            assert!(Vec3::Z.signed_unit_angle(invalid, Vec3::Y).is_err());
            assert!(Vec3::Z.signed_unit_angle(Vec3::X, invalid).is_err());
        }
        assert!(Vec3::Z.signed_unit_angle(Vec3::Z, Vec3::X).is_err());
        assert!(Vec3::Z.signed_unit_angle(Vec3::X, Vec3::Z).is_err());
    }

    #[test]
    fn distance_along_is_signed_and_ignores_the_sideways_offset() {
        let (o, d) = (Point3::new(1.0, 2.0, 3.0), Vec3::new(0.0, 1.0, 0.0));
        assert!((Point3::new(9.0, 6.0, -4.0).distance_along(o, d) - 4.0).abs() < 1e-12);
        assert!((Point3::new(1.0, -1.0, 3.0).distance_along(o, d) + 3.0).abs() < 1e-12);
        assert_eq!(o.distance_along(o, d), 0.0);
    }

    use super::*;

    /// A side with normal X, turned about Z to square with a line.
    #[test]
    fn square_turn_folds_to_the_nearer() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let turn = |l: [f64; 3]| z.square_turn(x, Vec3::from(l)).unwrap();
        assert!(turn([0.0, 1.0, 0.0]).abs() < 1e-12);
        assert!((turn([1.0, 1.0, 5.0]) + PI / 4.0).abs() < 1e-12);
        assert!((turn([1.0, 0.0, 0.0]) - PI / 2.0).abs() < 1e-12);
        assert!(z.square_turn(x, z).is_err());
        assert!(z.square_turn(x, Vec3::new(f64::NAN, 0.0, 0.0)).is_err());
        // Huge and tiny finite vectors: the same turn, never NaN.
        assert!((turn([1e200, 1e200, 0.0]) + PI / 4.0).abs() < 1e-12);
        assert!(
            (z.square_turn(x * 1e300, Vec3::new(1e-300, 1e-300, 0.0))
                .unwrap()
                + PI / 4.0)
                .abs()
                < 1e-12
        );
    }

    #[test]
    fn a_direction_takes_the_sense_of_another_and_none_without_length() {
        let y = Vec3::new(0.1, 1.0, 0.0);
        assert_eq!(
            Vec3::new(0.0, -2.0, 0.0).with_sense_of(y),
            Some(Vec3::new(0.0, 2.0, 0.0))
        );
        assert_eq!(
            Vec3::new(0.0, 2.0, 0.0).with_sense_of(y),
            Some(Vec3::new(0.0, 2.0, 0.0))
        );
        // Not along one line at all: the sense of the nearer half.
        assert_eq!(
            Vec3::new(1.0, -1.0, 0.0).with_sense_of(Vec3::new(0.0, 1.0, 0.0)),
            Some(Vec3::new(-1.0, 1.0, 0.0))
        );
        assert_eq!(Vec3::new(0.0, 0.0, 0.0).with_sense_of(y), None);
        assert_eq!(y.with_sense_of(Vec3::new(0.0, 0.0, 0.0)), None);
        assert_eq!(Vec3::new(f64::NAN, 1.0, 0.0).with_sense_of(y), None);
        // Squared lengths that overflow keep their sense (#21447 review).
        assert_eq!(
            Vec3::new(1e200, 0.0, 0.0).with_sense_of(Vec3::new(-1.0, 0.0, 0.0)),
            Some(Vec3::new(-1e200, 0.0, 0.0))
        );
        assert_eq!(
            Vec3::new(0.0, 1e200, 0.0).with_sense_of(Vec3::new(0.0, 1e300, 0.0)),
            Some(Vec3::new(0.0, 1e200, 0.0))
        );
        // Tiny but above the zero-length tolerance: still compared.
        assert_eq!(
            Vec3::new(0.0, -1e-9, 0.0).with_sense_of(y),
            Some(Vec3::new(0.0, 1e-9, 0.0))
        );
    }

    /// A reference nearly along the vector gives a short cross product, whose rounding made unit
    /// is long: the third axis is square to the other two all the same, and `x × y`.
    #[test]
    fn the_third_axis_is_square_to_a_vector_nearly_along_its_reference() {
        let x = Vec3::new(0.5961316176502437, 0.5128002363001726, -0.6177888086459569);
        let side = x.cross(Vec3::X).normalized().unwrap();
        let drawn = Vec3::new(0.5961316176504964, 0.5128002363009718, -0.6177888086450497);
        let leans = [1.0, 0.1, 1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 2e-12].map(|t| x + side * t);
        for y_ref in leans.into_iter().chain([drawn]) {
            let [a, b, c] = x.make_unit_ortho_vectors(Some(y_ref)).unwrap();
            for (p, q) in [(a, b), (b, c), (c, a)] {
                assert!(
                    p.dot(*q).abs() <= 8.0 * f64::EPSILON,
                    "{y_ref:?}: {}",
                    p.dot(*q)
                );
            }
            assert!(
                (a.cross(*b) - *c).length() <= 8.0 * f64::EPSILON,
                "{y_ref:?}"
            );
            assert!(b.dot(y_ref) > 0.0, "{y_ref:?}");
        }
    }

    /// Fuzz regression: when `|v|^2` overflows, upstream's unit vector underflows to zero
    /// and it fails; here the vector is scaled first, so it has a frame.
    #[test]
    fn ortho_vectors_on_overflow() {
        let v = Vec3::new(1.0, -1.0, -1e300);
        let [x, y, z] = v.make_unit_ortho_vectors(None).unwrap();
        assert!((x.as_vec() + Vec3::Z).length() < 1e-15);
        for (a, b) in [(x, y), (y, z), (z, x)] {
            assert!(a.dot(*b).abs() < 1e-15);
        }
        assert!(Vec3::ZERO.make_unit_ortho_vectors(None).is_err());
        assert!(
            Vec3::new(f64::NAN, 0.0, 1.0)
                .make_unit_ortho_vectors(None)
                .is_err()
        );
    }
    use crate::math::EFF_ZERO_RAD;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= EFF_ZERO
    }

    fn close3(v: Vec3, x: f64, y: f64, z: f64) -> bool {
        close(v.x, x) && close(v.y, y) && close(v.z, z)
    }

    /// `my_test_vector3d` (`tests/prog_test/src/smCurveTest.cpp:1907`), owned parts.
    #[test]
    fn upstream_my_test_vector3d() {
        let mut v3 = Vec3::from([1.0, 2.0, 2.0]);
        assert!(close(v3.length_squared(), 9.0));
        let mut v4 = Vec3::new(3.0, 4.0, 0.0);
        assert!(close(v4.length(), 5.0));
        let mut v5 = v4;
        v4 = -v4;
        let mut v6 = v5;
        v6 += v4;
        assert!(close3(v6, 0.0, 0.0, 0.0));
        v6 -= v4;
        assert!(close3(v6, 3.0, 4.0, 0.0));

        v3 = v3.normalized().unwrap().as_vec();
        assert!(close(v3.length(), 1.0));
        assert!(close(v3.dot(v3), 1.0));

        let v8 = Vec3::new(5.0, 1.0, 2.0);
        let v9 = Vec3::new(1.0, 3.0, 6.0);
        assert!(close(v8.to_point().distance(v9.to_point()), 6.0));
        assert!(close(v8.angle_between(v9).unwrap(), 1.0022805307621478));
        v5 = Vec3::new(0.0, 0.0, 1.0);
        assert!(close(
            v5.ccw_angle_between(v8, v9).unwrap(),
            1.0516502125483738
        ));
        assert!(close(v8.to_point().distance_squared(v4.to_point()), 93.0));
        assert!(!v8.to_point().closer_than(1.0, v9.to_point()));
        assert!(close(v8.min_dimension(), 1.0));
        assert!(close(v8.max_dimension(), 5.0));

        let v10 = Vec3::new(-5.0, -1.0, -2.0);
        assert_eq!(v10 + v8, Vec3::ZERO);
        assert_eq!(v8 - v8, Vec3::ZERO);
        let mut v11 = v8 * 2.0;
        assert!(close3(v11, 10.0, 2.0, 4.0));
        v11 *= 3.0;
        assert!(close3(v11, 30.0, 6.0, 12.0));
        assert!(close3(v8 / 2.0, 2.5, 0.5, 1.0));
        v11 /= 2.0;
        assert!(close3(v11, 15.0, 3.0, 6.0));
        assert!(close3(v8.multiply(v9), 5.0, 3.0, 12.0));
        assert_eq!(v8[Axis::X], 5.0);
        v11[Axis::Y] = 7.0;
        assert_eq!(v11.y, 7.0);
        let mut p = v8.to_point();
        p[Axis::Z] = -1.0;
        assert_eq!(Axis::ALL.map(|a| p[a]), [5.0, 1.0, -1.0]);

        let mut tmp0 = Vec3::new(0.0, 0.0, 1.0);
        let mut tmp1 = Vec3::new(0.0, 1.0, 0.0);
        let mut v21 = tmp1.to_point() - tmp0.to_point();
        assert!(close3(v21, 0.0, 1.0, -1.0));
        let mut v22 = Vec3::from(Vec2::new(1.0, 0.0));
        assert!(close3(v22, 1.0, 0.0, 0.0));
        assert!(!v21.is_invalid());

        tmp0 = Vec3::new(1.0, 1.0, 1.0);
        tmp1 = Vec3::new(3.0, 3.0, 3.0);
        assert!(tmp0.is_colinear_with(tmp1, Point3::ORIGIN, Point3::new(1.0, 1.0, 1.0)));
        assert!(tmp0.is_parallel_to(tmp1, 1.0e-6_f64.to_radians()));
        tmp1 = Vec3::new(-3.0, 2.0, 1.0);
        assert!(tmp0.is_perpendicular_to(tmp1, 1.0e-6_f64.to_radians()));
        v21 = Vec3::new(0.0, 2.0, 1.0);
        assert!(tmp0.is_inside_sector(tmp1, v21, v22));
        assert!(close(tmp0.triple_product(v21, v22), -1.0));

        tmp0 = Vec3::new(0.0, 1.0, 0.0);
        tmp1 = Vec3::new(0.0, 2.0, 1.0);
        let [x, y, z] = tmp0.make_unit_ortho_vectors(Some(tmp1)).unwrap();
        assert!(close3(*x, 0.0, 1.0, 0.0));
        assert!(close3(*y, 0.0, 0.0, 1.0));
        assert!(close3(*z, 1.0, 0.0, 0.0));
        v22 = *y;

        tmp1 = tmp1.unit_or_z();
        assert!(close3(tmp0.project_to_plane(tmp1), 0.0, 0.2, -0.4));
        assert!(close3(
            tmp0.to_point()
                .project_point_to_plane(v22.to_point(), tmp1)
                .to_vec(),
            0.0,
            0.6,
            -0.2
        ));

        let half_pi = core::f64::consts::FRAC_PI_2;
        tmp1 = Vec3::new(0.0, 0.0, 1.0);
        assert!(close3(
            tmp0.rotate_vec_about_axis(UnitVec3::Z, half_pi),
            -1.0,
            0.0,
            0.0
        ));
        assert!(close3(tmp0.normal_in_plane(tmp1), 0.0, 0.0, 1.0));
        assert!(close3(tmp0.unitized_derivative(tmp1), 0.0, 0.0, 1.0));

        let tmp2 = Vec3::ZERO;
        let [d1, d2] = tmp0.unitized_derivative2(tmp1, tmp2).unwrap();
        assert!(close3(d1, 0.0, 0.0, 1.0));
        assert!(close3(d2, 0.0, -1.0, 0.0));
        let [d1, d2, d3] = tmp0.unitized_derivative3(tmp1, tmp2, Vec3::ZERO).unwrap();
        assert!(close3(d1, 0.0, 0.0, 1.0));
        assert!(close3(d2, 0.0, -1.0, 0.0));
        assert!(close3(d3, 0.0, 0.0, -3.0));

        let dc = tmp0.derivative_of_cross_product(tmp1, Vec3::new(-1.0, 0.0, 0.0), Vec3::ZERO);
        assert!(close3(dc, 0.0, 1.0, 0.0));

        let sol = Vec3::new(0.0, 3.0, 6.0)
            .solve_two_linear_equations(Vec3::new(5.0, 2.0, 9.0))
            .unwrap();
        assert!(close(sol.x, 1.0) && close(sol.y, 2.0));

        let mut a = Vec3::new(2.0, 3.0, 1.0);
        let mut b = Vec3::new(4.0, 1.0, 5.0);
        core::mem::swap(&mut a, &mut b);
        assert!(close3(a.cross(b), -14.0, 6.0, 10.0));

        assert!(Vec3::new(3.0, 6.0, 5.0).approx_eq(Vec3::new(3.0, 6.0, 5.0)));
        assert!(!Vec3::new(3.0, 6.0, 5.0).approx_eq(Vec3::new(3.0, 7.0, 5.0)));
    }

    #[test]
    fn normalized_edge_cases() {
        assert_eq!(Vec3::ZERO.normalized(), None);
        assert_eq!(Vec3::new(1e-13, 0.0, 0.0).normalized(), None);
        assert_eq!(Vec3::new(1e-13, 0.0, 0.0).unit_or_z(), Vec3::Z);
        let n = Vec3::new(0.6, 0.0, 0.8);
        assert_eq!(n.normalized().unwrap().as_vec(), n);
        assert_eq!(
            Vec3::new(3.0, 0.0, 4.0).normalized().unwrap().as_vec(),
            Vec3::new(0.6, 0.0, 0.8)
        );
        // Not finite: no direction. Overflowing square: scaled, so it has one.
        assert_eq!(Vec3::new(f64::NAN, 0.0, 1.0).normalized(), None);
        assert_eq!(Vec3::new(0.0, f64::INFINITY, 1.0).normalized(), None);
        let big = Vec3::new(0.0, 3e200, -4e200).normalized().unwrap();
        assert!((big.as_vec() - Vec3::new(0.0, 0.6, -0.8)).length() < 1e-15);
    }

    #[test]
    fn direction_cosine_checks_lengths_and_normalizes() {
        let x = Vec3::new(2.0, 0.0, 0.0);
        let y = Vec3::new(0.0, 3.0, 0.0);
        let min = 1e-9;
        assert_eq!(x.direction_cosine(y, min), Some(0.0));
        assert_eq!(x.direction_cosine(-x, min), Some(-1.0));
        assert_eq!(x.direction_cosine(x, min), Some(1.0));
        assert_eq!(x.direction_cosine(Vec3::new(min, 0.0, 0.0), min), None);
        assert_eq!(Vec3::new(0.0, 0.0, 0.0).direction_cosine(x, min), None);
        assert_eq!(Vec3::new(f64::NAN, 0.0, 0.0).direction_cosine(x, min), None);
        assert_eq!(x.direction_cosine(y, f64::NAN), None);
        assert_eq!(x.direction_cosine(y, -1.0), None);
    }

    #[test]
    fn length_and_unit_holds_at_any_finite_length() {
        // (3, 0, 4) scaled so its squared length underflows or overflows
        let unit = Vec3::new(0.6, 0.0, 0.8);
        for s in [1.0, 1e-200, 1e200, 1e-300, 1e300] {
            let (length, u) = Vec3::new(3.0 * s, 0.0, 4.0 * s).length_and_unit().unwrap();
            assert!((length / s - 5.0).abs() < 1e-12, "{s:e}: {length:e}");
            assert!((*u - unit).length() < 1e-15, "{s:e}: {u:?}");
        }
        let (length, u) = Vec3::new(f64::MAX, f64::MAX, 0.0)
            .length_and_unit()
            .unwrap();
        assert_eq!(length, f64::INFINITY);
        let half = core::f64::consts::FRAC_1_SQRT_2;
        assert!((*u - Vec3::new(half, half, 0.0)).length() < 1e-15, "{u:?}");
        for v in [
            Vec3::ZERO,
            Vec3::new(-0.0, 0.0, -0.0),
            Vec3::new(f64::NAN, 0.0, 1.0),
            Vec3::new(0.0, f64::NEG_INFINITY, 1.0),
        ] {
            assert_eq!(v.length_and_unit(), None, "{v:?}");
        }
    }

    #[test]
    fn cyclic_axis_coordinates_preserve_orientation_and_bits() {
        let xyz = [1, 2, 3];
        let p = [-0.0_f64, f64::from_bits(1), f64::MAX];
        for (axis, local) in Axis::ALL.into_iter().zip([[2, 3, 1], [3, 1, 2], xyz]) {
            assert_eq!(axis.cyclic_to_last(xyz), local);
            assert_eq!(axis.cyclic_from_last(local), xyz);
            let restored = axis.cyclic_from_last(axis.cyclic_to_last(p));
            assert_eq!(restored.map(f64::to_bits), p.map(f64::to_bits));
        }
    }

    #[test]
    fn a_canonical_axis_direction_is_one_orientation_at_any_scale() {
        let half = core::f64::consts::FRAC_1_SQRT_2;
        // unit vectors: the largest component turns positive, the first of equal ones decides
        for (v, expected) in [
            (Vec3::new(0.0, -1.0, 0.0), Vec3::Y),
            (Vec3::new(0.0, 0.0, 1.0), Vec3::Z),
            (Vec3::new(half, -half, 0.0), Vec3::new(half, -half, 0.0)),
            (Vec3::new(-half, half, 0.0), Vec3::new(half, -half, 0.0)),
        ] {
            assert_eq!(v.canonical_axis_direction(), expected, "{v:?}");
        }
        // X within a relative 1e-12 of the larger Y still ties first, whichever way the axis points
        let (x, y) = (half, half * (1.0 + 1e-12));
        for v in [Vec3::new(-x, y, 0.0), Vec3::new(x, -y, 0.0)] {
            assert_eq!(v.canonical_axis_direction(), Vec3::new(x, -y, 0.0), "{v:?}");
        }
        // below 1e-9 a zero component never decides; the length is kept
        for (y, z) in [(1e-10, 0.0), (0.0, 1e-200), (0.0, 5e-324)] {
            for sign in [1.0, -1.0] {
                let v = Vec3::new(0.0, sign * y, sign * z);
                assert_eq!(v.canonical_axis_direction(), Vec3::new(0.0, y, z), "{v:?}");
            }
        }
        assert_eq!(Vec3::ZERO.canonical_axis_direction(), Vec3::ZERO);
    }

    /// An axis comes out unit and pointing its largest component positive, whichever way it
    /// was given; a vector too short or not finite has no direction.
    #[test]
    fn a_unit_axis_direction_is_unit_and_oriented() {
        let unit = |x, y, z| {
            Vec3::new(x, y, z)
                .unit_axis_direction(1e-9)
                .map(UnitVec3::as_vec)
        };
        assert_eq!(unit(0.0, -2.0, 0.0), Some(Vec3::Y));
        assert_eq!(unit(0.0, 0.0, 4.0), Some(Vec3::Z));
        assert_eq!(unit(-3.0, 4.0, 0.0), Some(Vec3::new(-0.6, 0.8, 0.0)));
        assert_eq!(unit(0.0, 0.0, 0.0), None);
        assert_eq!(unit(1e-10, 0.0, 0.0), None);
        assert_eq!(unit(f64::NAN, 1.0, 0.0), None);
        assert_eq!(unit(f64::INFINITY, 0.0, 0.0), None);
    }

    #[test]
    fn degenerate_paths() {
        // Zero-length self: derivatives pass through.
        let d = Vec3::new(1.0, 2.0, 3.0);
        assert_eq!(Vec3::ZERO.unitized_derivative(d), d);
        assert_eq!(Vec3::ZERO.unitized_derivative2(d, -d), Err([d, -d]));
        assert_eq!(Vec3::ZERO.unitized_derivative3(d, d, d), Err([d, d, d]));
        // Zero vectors are neither parallel nor perpendicular.
        assert_eq!(Vec3::ZERO.alignment(Vec3::X, 1.0), Alignment::Neither);
        assert!(!Vec3::X.is_perpendicular_to(Vec3::ZERO, 1.0));
        assert_eq!(
            Vec3::X.alignment(-Vec3::X, EFF_ZERO_RAD),
            Alignment::Opposite
        );
        assert_eq!(Vec3::X.alignment(Vec3::X, EFF_ZERO_RAD), Alignment::Same);
        assert_eq!(Vec3::X.alignment(Vec3::Y, 1.0), Alignment::Neither);
        assert!(Vec3::X.angle_between(Vec3::ZERO).is_err());
        // Parallel to the projection axis gives 0.
        assert_eq!(Vec3::Z.ccw_angle_between(Vec3::Z, Vec3::X).unwrap(), 0.0);
        assert!(close(
            Vec3::Z.ccw_angle_between(Vec3::Y, Vec3::X).unwrap(),
            -PI / 2.0
        ));
        assert!(Vec3::ZERO.make_unit_ortho_vectors(None).is_err());
        let [x, y, z] = Vec3::new(0.0, 5.0, 0.0)
            .make_unit_ortho_vectors(None)
            .unwrap();
        assert_eq!((*x, *y, *z), (Vec3::Y, Vec3::Z, Vec3::X));
        assert!(
            Vec3::new(1.0, 2.0, 3.0)
                .solve_two_linear_equations(Vec3::new(2.0, 4.0, 6.0))
                .is_err()
        );
        // Rotation about the vector itself is the identity.
        assert_eq!(Vec3::Z.rotate_vec_about_axis(UnitVec3::Z, 1.0), Vec3::Z);
        assert!(Vec3::X.is_colinear_with(
            Vec3::Y,
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0)
        ));
    }

    #[test]
    fn operators_and_predicates() {
        let mut v = Vec3::new(1.0, 2.0, 3.0);
        v /= 1e-13;
        assert_eq!(v, Vec3::new(1.0, 2.0, 3.0));
        let mut z = Vec3::ZERO;
        z /= 0.0;
        assert_eq!(z, Vec3::ZERO);
        assert!((Vec3::ZERO / 0.0).x.is_nan());
        assert!(Vec3::new(f64::NAN, 0.0, 0.0).is_invalid());
        assert!(Vec3::new(1e19, 0.0, 0.0).is_invalid());
        assert!(!Vec3::new(1e17, 0.0, 0.0).is_invalid());
        assert_eq!(sqrt(-1.0), 0.0);
        assert_eq!(cbrt(27.0), 3.0);
        assert_eq!(acos(1.5), 0.0);
        assert_eq!(acos(-1.5), PI);
        assert_eq!(asin(-1.5), -PI / 2.0);
    }
}
