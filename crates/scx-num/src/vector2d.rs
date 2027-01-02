// Moved from solidcore `solidcore/crates/solidcore/src/geom/vector2d.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: `source/SMLib/inc/SmVector2d.h`,
// `source/SMLib/src/SmVector2d.cpp`.
// Changes: errors are `NumError` / `NumFailure` (`SolidError`, `GeomFailure` at the pin); paths.
// No `SM_UNDEF_DOUBLE` sentinel (`docs/01-architecture.md` §10.1): `UNDEF`, `set_uninitialized`
// and `is_initialized` are gone (an unset vector is `None`); the test
// `upstream_my_test_vector2d` drops its unset-vector checks.
// Then the transcendental functions became `fmath`'s (correctly rounded, the same bits on every
// platform) in place of the C library's, so results may differ from the pin's in the last bit.
// Then `component(usize) -> Result<f64>` and `component_mut` became `Index<Axis2>` and
// `IndexMut<Axis2>`, so no index is out of range; their failure tests went with them.
// Then `Vec2` and `Point2` became generic over their scalar (`T = f64`), as `Vec3` and `Point3`
// are: `new`, `map`, `Neg`, `Add`, `Sub`, `Mul<T>` and point ± vector for any ring, so a 2-D
// curve evaluates in intervals (research 63 §3); everything else stays `f64`. `UnitVec2::perp`,
// `UnitVec2::X` and `UnitVec2::Y` are new (a 2-D frame's axes).
// Then `Point2::value_cmp` is new.
//! Two-dimensional vectors and points ([`Vec2`] / [`Point2`]), usually surface
//! parameters `(u, v)`: arithmetic, lengths, distances, unitizing, rotation and angles.
//!
//! Upstream: `source/SMLib/inc/SmVector2d.h`, `source/SMLib/src/SmVector2d.cpp`.
//!
//! | Rust                                   | Upstream                                         |
//! |----------------------------------------|--------------------------------------------------|
//! | [`Vec2`]                               | `SmVector2d`                                     |
//! | [`Point2`]                             | `SmPoint2d` (same class upstream; here distinct) |
//! | [`UnitVec2`]                           | a unitized `SmVector2d`                          |
//! | [`Vec2::new`]                          | `SmVector2d(double, double)`, `Set`              |
//! | [`Vec2::from_array`], `From<[f64; 2]>` | `SmVector2d(double *)`                           |
//! | `Copy` / assignment                    | copy constructor, `operator=(const SmVector2d&)`, `Copy` |
//! | [`Vec2::from_xy`]                      | `operator=(const SmVector3d&)`                   |
//! | [`Vec2::is_zero`]                      | `IsZero`                                         |
//! | [`Vec2::length_squared`]               | `LengthSquared`                                  |
//! | [`Vec2::length`]                       | `Length`                                         |
//! | [`Vec2::dot`]                          | `Dot`                                            |
//! | `Neg`, `Add`, `Sub`                    | `operator-(v)`, `operator+`, `operator-`         |
//! | `Mul<f64>`, `f64 * Vec2`               | `operator*(v, d)`, `operator*(d, v)`             |
//! | `Div<f64>`                             | `operator/(v, d)`                                |
//! | `AddAssign`, `SubAssign`, `MulAssign`  | `operator+=`, `operator-=`, `operator*=`         |
//! | [`Vec2::normalized`]                   | `Unitize`                                        |
//! | [`Point2::distance`]                   | `DistanceBetween`                                |
//! | [`Point2::distance_squared`]           | `DistanceBetweenSquared`                         |
//! | [`Point2::closer_than`]                | `CloserThan`                                     |
//! | [`Vec2::max_dimension`]                | `GetMaxDimension`                                |
//! | [`Vec2::swap_xy`]                      | `SwapXY`                                         |
//! | [`Vec2::rotate`]                       | `Rotate`                                         |
//! | [`Vec2::approx_eq`]                    | `operator==`                                     |
//! | [`Vec2::approx_ne`]                    | `operator!=`                                     |
//! | `v[Axis2::X]` ([`Axis2`], `Index`/`IndexMut`) | `operator[](ULONG) const`, `operator[](ULONG)` |
//! | [`Vec2::angle_between`]                | `AngleBetween`                                   |
//! | [`Vec2::ccw_angle_between`]            | `CCWAngleBetween`                                |
//!
//! Deviations:
//! - Out-params and `SmStatus` become return values: `angle_between` and
//!   `ccw_angle_between` return `Result`; `SM_ERR_INVALID_INPUT` is
//!   [`crate::error::NumError::InvalidInput`]. `Unitize` is [`Vec2::normalized`], an `Option` of a
//!   [`UnitVec2`]: `None` where upstream fails (and leaves the vector unchanged), and also
//!   for a non-finite vector, which upstream "unitizes" to NaN. An overflowing square is
//!   scaled first.
//! - [`Vec2::length`] and [`Point2::distance`] use [`fmath::hypot`](crate::fmath::hypot)
//!   (correctly rounded, no overflow) where upstream takes `sqrt(x*x + y*y)`, and
//!   [`Vec2::normalized`] rounds each component of `v / |v|` correctly: last-bit
//!   differences, and answers past `1e154` (PF1607).
//! - Points and vectors are distinct types (upstream: one class): distances are on
//!   [`Point2`], lengths and angles on [`Vec2`].
//! - Upstream's tolerant `operator==` / `operator!=` are [`Vec2::approx_eq`] /
//!   [`Vec2::approx_ne`]; Rust `==` (`PartialEq`) is exact component equality.
//! - `Default` is the zero vector. Upstream's default constructor gives an unset vector
//!   (both components `SM_UNDEF_DOUBLE`); here an unset vector is an `Option<Vec2>`.
//! - `operator[]` takes an [`Axis2`], so no index is out of range. Upstream's answered `0.0`
//!   (const) or dereferenced `NULL` (non-const) for an index other than 0 or 1.
//! - `SM_ASSERT_BREAK` checks are compiled out upstream (release build) and omitted.
//! - `sm_sqrt`, `sm_acos`, `sm_asin` (`SmMath.cpp`) come from [`crate::vector3d`];
//!   `SM_IS_ZERO_SQUARED` = `SmTol::InTol(a, SmTol::GetScaledZeroSq())` calls
//!   [`crate::tol`].

use core::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

use crate::angle::wrap_angle;
use crate::error::Result;
use crate::math::{EFF_ZERO, EFF_ZERO_SQ, PI, Vec3};

/// A 2D displacement or direction (`SmVector2d` in its vector role), such as a step in a
/// surface's parameters. A position is a [`Point2`].
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Vec2<T = f64> {
    /// X (or `u`) component.
    pub x: T,
    /// Y (or `v`) component.
    pub y: T,
}

/// A 2D position (`SmPoint2d`, an alias of `SmVector2d` upstream), typically a surface
/// parameter pair `(u, v)`. Affine as [`Point3`](crate::vector3d::Point3) is: `point - point`
/// is a [`Vec2`], `point ± vec` a point.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Point2<T = f64> {
    /// X (or `u`) coordinate.
    pub x: T,
    /// Y (or `v`) coordinate.
    pub y: T,
}

/// A coordinate axis of the plane: what indexes a [`Vec2`] or a [`Point2`] (`v[Axis2::Y]`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Axis2 {
    /// The x (or `u`) axis.
    X,
    /// The y (or `v`) axis.
    Y,
}

impl Axis2 {
    /// Both axes, x first.
    pub const ALL: [Self; 2] = [Self::X, Self::Y];
}

impl core::ops::Index<Axis2> for Vec2 {
    type Output = f64;
    fn index(&self, axis: Axis2) -> &f64 {
        match axis {
            Axis2::X => &self.x,
            Axis2::Y => &self.y,
        }
    }
}

impl core::ops::IndexMut<Axis2> for Vec2 {
    fn index_mut(&mut self, axis: Axis2) -> &mut f64 {
        match axis {
            Axis2::X => &mut self.x,
            Axis2::Y => &mut self.y,
        }
    }
}

impl core::ops::Index<Axis2> for Point2 {
    type Output = f64;
    fn index(&self, axis: Axis2) -> &f64 {
        match axis {
            Axis2::X => &self.x,
            Axis2::Y => &self.y,
        }
    }
}

impl core::ops::IndexMut<Axis2> for Point2 {
    fn index_mut(&mut self, axis: Axis2) -> &mut f64 {
        match axis {
            Axis2::X => &mut self.x,
            Axis2::Y => &mut self.y,
        }
    }
}

/// A 2D direction: a [`Vec2`] of length 1 (its square within [`EFF_ZERO_SQ`] of 1), both
/// components finite. Made by [`Vec2::normalized`]; read through `Deref`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UnitVec2(Vec2);

impl UnitVec2 {
    /// `v` as a direction, unchanged: for a caller that has checked it is unit within
    /// rounding ([`Frame2::from_axis`](crate::frame::Frame2::from_axis)).
    pub(crate) const fn kept(v: Vec2) -> Self {
        Self(v)
    }

    /// The direction as a plain vector.
    #[must_use]
    pub const fn as_vec(self) -> Vec2 {
        self.0
    }

    /// Unit X.
    pub const X: Self = Self(Vec2::new(1.0, 0.0));
    /// Unit Y.
    pub const Y: Self = Self(Vec2::new(0.0, 1.0));

    /// The direction turned a quarter turn counter-clockwise, `(-y, x)`: exact, so unit.
    #[must_use]
    pub const fn perp(self) -> Self {
        Self(Vec2::new(-self.0.y, self.0.x))
    }

    /// The direction at `angle` radians counter-clockwise from X: `(cos, sin)` by
    /// [`fmath::sin_cos`](crate::fmath::sin_cos). `None` for an angle that is not finite.
    /// Correctly rounded components keep the square within a few ulps of 1, well inside
    /// [`EFF_ZERO_SQ`].
    #[must_use]
    pub fn from_angle(angle: f64) -> Option<Self> {
        if !angle.is_finite() {
            return None;
        }
        let (sin, cos) = crate::fmath::sin_cos(angle);
        Some(Self(Vec2::new(cos, sin)))
    }
}

impl core::ops::Deref for UnitVec2 {
    type Target = Vec2;
    fn deref(&self) -> &Vec2 {
        &self.0
    }
}

impl From<UnitVec2> for Vec2 {
    fn from(u: UnitVec2) -> Self {
        u.0
    }
}

/// The reverse direction, still unit.
impl Neg for UnitVec2 {
    type Output = Self;
    fn neg(self) -> Self {
        Self(-self.0)
    }
}

impl<T> Vec2<T> {
    /// Creates a vector from its components (`SmVector2d(dX, dY)`, `Set`).
    #[must_use]
    pub const fn new(x: T, y: T) -> Self {
        Self { x, y }
    }

    /// The vector with each component mapped by `f`, x first.
    #[must_use]
    pub fn map<U>(self, mut f: impl FnMut(T) -> U) -> Vec2<U> {
        Vec2::new(f(self.x), f(self.y))
    }
}

impl<T> Point2<T> {
    /// Creates a point from its coordinates.
    #[must_use]
    pub const fn new(x: T, y: T) -> Self {
        Self { x, y }
    }

    /// The point with each coordinate mapped by `f`, x first.
    #[must_use]
    pub fn map<U>(self, mut f: impl FnMut(T) -> U) -> Point2<U> {
        Point2::new(f(self.x), f(self.y))
    }
}

impl Vec2 {
    /// The zero vector.
    pub const ZERO: Self = Self::new(0.0, 0.0);
    /// The unit vector along X.
    pub const X: Self = Self::new(1.0, 0.0);
    /// The unit vector along Y.
    pub const Y: Self = Self::new(0.0, 1.0);

    /// Creates a vector from `[x, y]` (`SmVector2d(double *)`).
    #[must_use]
    pub const fn from_array(a: [f64; 2]) -> Self {
        Self::new(a[0], a[1])
    }

    /// Components as an array `[x, y]`.
    #[must_use]
    pub const fn to_array(self) -> [f64; 2] {
        [self.x, self.y]
    }

    /// The `x` and `y` of a 3D vector, dropping `z`
    /// (`operator=(const SmVector3d&)`).
    #[must_use]
    pub const fn from_xy(v: Vec3) -> Self {
        Self::new(v.x, v.y)
    }

    /// The point this displacement reaches from the origin: the same coordinates.
    #[must_use]
    pub const fn to_point(self) -> Point2 {
        Point2::new(self.x, self.y)
    }

    /// True when the length is below `tol` (`IsZero`; upstream default
    /// `tol` is [`EFF_ZERO`]).
    #[must_use]
    pub fn is_zero(self, tol: f64) -> bool {
        self.length_squared() < tol * tol
    }

    /// Squared Euclidean length, `(x*x) + (y*y)` (`LengthSquared`).
    #[must_use]
    pub fn length_squared(self) -> f64 {
        (self.x * self.x) + (self.y * self.y)
    }

    /// Euclidean length (`Length`): [`fmath::hypot`](crate::fmath::hypot), correctly rounded
    /// and free of overflow and underflow on the way (upstream's `sqrt(x*x + y*y)` rounds
    /// three times and overflows past `1e154`). Compare lengths by
    /// [`Vec2::length_squared`].
    #[must_use]
    pub fn length(self) -> f64 {
        crate::fmath::hypot(self.x, self.y)
    }

    /// Dot product, `(x*o.x) + (y*o.y)` (`Dot`).
    #[must_use]
    pub fn dot(self, o: Self) -> f64 {
        (self.x * o.x) + (self.y * o.y)
    }

    /// The unit vector in this direction (`Unitize`): `None` for a vector whose squared
    /// length is below [`EFF_ZERO_SQ`] or is not finite.
    ///
    /// A vector whose squared length is within [`EFF_ZERO_SQ`] of 1 is returned unchanged (the
    /// true unit lies within `5e-25` relative of it, so that is its correct rounding).
    /// Otherwise each component of `v / |v|` is correctly rounded (`fmath::unit2`: one
    /// rounding of each component from the double-double root that `hypot` takes, the
    /// near-ties decided exactly), at any length, also past `f64::MAX`: never farther from the
    /// true direction than any other rounding, upstream's `x / sqrt(x*x + y*y)` included
    /// (PF1607, research 95 D1).
    #[must_use]
    pub fn normalized(self) -> Option<UnitVec2> {
        if !self.is_finite() {
            return None;
        }
        let len_sq = self.length_squared();
        if len_sq < EFF_ZERO_SQ {
            return None;
        }
        if (len_sq - 1.0).abs() > EFF_ZERO_SQ {
            let (x, y) = scx_fmath::internal::unit2(self.x, self.y);
            return Some(UnitVec2(Self::new(x, y)));
        }
        Some(UnitVec2(self))
    }

    /// The length and the unit direction of a vector of any finite length, each correctly
    /// rounded (not upstream). The direction is exact to rounding however short or long the
    /// vector is; the length is infinite past `f64::MAX`. For a caller with its own least
    /// length: [`Vec2::normalized`] has none below `1e-12`.
    ///
    /// `None` for a component that is not finite, or the zero vector.
    #[must_use]
    pub fn length_and_unit(self) -> Option<(f64, UnitVec2)> {
        if !self.is_finite() || self == Self::ZERO {
            return None;
        }
        let (x, y) = scx_fmath::internal::unit2(self.x, self.y);
        Some((self.length(), UnitVec2(Self::new(x, y))))
    }

    /// The z component of the 3-D cross product of the two vectors in the xy plane,
    /// `(x * o.y) - (y * o.x)`: positive when `o` turns counter-clockwise from `self`.
    #[must_use]
    pub fn cross(self, o: Self) -> f64 {
        (self.x * o.y) - (self.y * o.x)
    }

    /// The vector turned a quarter turn counter-clockwise, `(-y, x)`: exact.
    #[must_use]
    pub const fn perp(self) -> Self {
        Self::new(-self.y, self.x)
    }

    /// The angle of the vector counter-clockwise from X, in radians in `(-pi, pi]`:
    /// [`fmath::atan2`](crate::fmath::atan2)`(y, x)` with -pi as pi ([`wrap_angle`]). 0 for the
    /// zero vector. The signs of zeros make no difference to it.
    #[must_use]
    pub fn angle(self) -> f64 {
        // atan2 gives the zero vector 0, pi or -pi, by the signs of its zeros
        if self == Self::ZERO {
            return 0.0;
        }
        wrap_angle(crate::fmath::atan2(self.y, self.x))
    }

    /// Whether both components are finite.
    #[must_use]
    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite()
    }

    /// Largest absolute coordinate (`GetMaxDimension`).
    #[must_use]
    pub fn max_dimension(self) -> f64 {
        if self.x.abs() > self.y.abs() {
            self.x.abs()
        } else {
            self.y.abs()
        }
    }

    /// The vector with `x` and `y` exchanged (`SwapXY`).
    #[must_use]
    pub const fn swap_xy(self) -> Self {
        Self::new(self.y, self.x)
    }

    /// The vector rotated counter-clockwise by `ang_rad` about the Z axis (`Rotate`).
    #[must_use]
    pub fn rotate(self, ang_rad: f64) -> Self {
        let cos = crate::fmath::cos(ang_rad);
        let sin = crate::fmath::sin(ang_rad);
        Self::new(cos * self.x - sin * self.y, sin * self.x + cos * self.y)
    }

    /// Upstream's tolerant equality (`operator==`): the L1 distance is below
    /// `EFF_ZERO * (1 + self.max_dimension())`. Not symmetric in general.
    #[must_use]
    pub fn approx_eq(self, o: Self) -> bool {
        let scale = 1.0 + self.max_dimension();
        let dist = (self.x - o.x).abs() + (self.y - o.y).abs();
        dist < EFF_ZERO * scale
    }

    /// Upstream's tolerant inequality (`operator!=`): the L1 distance is at least
    /// `EFF_ZERO * (1 + self.max_dimension())`. Both this and [`Vec2::approx_eq`]
    /// are false when the distance is NaN.
    #[must_use]
    pub fn approx_ne(self, o: Self) -> bool {
        let scale = 1.0 + self.max_dimension();
        let dist = (self.x - o.x).abs() + (self.y - o.y).abs();
        dist >= EFF_ZERO * scale
    }

    /// Angle between two vectors in radians, in `[0, PI]` (`AngleBetween`).
    ///
    /// Uses `acos` of the normalised dot product when its square is below `0.81`,
    /// else `asin` of the normalised cross product (more accurate near `0` and `PI`).
    /// Fails for a non-finite component or either squared length within
    /// `EFF_ZERO_SQ` of zero.
    pub fn angle_between(self, o: Self) -> Result<f64> {
        Vec3::from(self).angle_between_for(o.into(), "geom::vector2d::Vec2::angle_between")
    }

    /// Counter-clockwise angle from `self` to `o` in radians, in `[0, 2*PI)`
    /// (`CCWAngleBetween`).
    ///
    /// Pairs whose cross product is in `[-2 * scaled_zero, 0)` snap to `0` or `PI`;
    /// tangent vectors give `0`, never `2*PI`.
    pub fn ccw_angle_between(self, o: Self) -> Result<f64> {
        let mut ang = self.angle_between(o)?;
        let a = o.max_dimension();
        let b = self.max_dimension();
        let mut scaled_zero = EFF_ZERO * (1.0 + a.max(b));
        let mut cross = self.cross(o);
        if cross.is_nan() || (cross == 0.0 && ang > 0.0 && ang < PI) {
            // Both products overflowed, or a nonzero sine survived a cross
            // rounded to zero. Scale the snap threshold with the products.
            let (s, t) = (crate::dense::unit_scale(b), crate::dense::unit_scale(a));
            cross = (self * s).cross(o * t);
            scaled_zero = scaled_zero * s * t;
        }
        if cross < -2.0 * scaled_zero {
            ang = 2.0 * PI - ang;
            if ang == 2.0 * PI {
                return Ok(0.0);
            }
        } else if cross < 0.0 {
            ang = if ang.abs() < 0.1 { 0.0 } else { PI };
        }
        Ok(ang)
    }
}

impl Point2 {
    /// The origin.
    pub const ORIGIN: Self = Self::new(0.0, 0.0);

    /// Creates a point from `[x, y]`.
    #[must_use]
    pub const fn from_array(a: [f64; 2]) -> Self {
        Self::new(a[0], a[1])
    }

    /// Coordinates as an array `[x, y]`.
    #[must_use]
    pub const fn to_array(self) -> [f64; 2] {
        [self.x, self.y]
    }

    /// The displacement from the origin to this point: the same coordinates.
    #[must_use]
    pub const fn to_vec(self) -> Vec2 {
        Vec2::new(self.x, self.y)
    }

    /// Distance between two points (`DistanceBetween`).
    #[must_use]
    pub fn distance(self, o: Self) -> f64 {
        (self - o).length()
    }

    /// Squared distance between two points (`DistanceBetweenSquared`).
    #[must_use]
    pub fn distance_squared(self, o: Self) -> f64 {
        (self - o).length_squared()
    }

    /// True when the distance to `o` is at most `max` (`CloserThan`).
    ///
    /// Rejects early when either coordinate difference alone exceeds `max`.
    #[must_use]
    pub fn closer_than(self, max: f64, o: Self) -> bool {
        !((self.x - o.x).abs() > max
            || (self.y - o.y).abs() > max
            || ((self.x - o.x) * (self.x - o.x) + (self.y - o.y) * (self.y - o.y)) > max * max)
    }

    /// Largest absolute coordinate (`GetMaxDimension`).
    #[must_use]
    pub fn max_dimension(self) -> f64 {
        self.to_vec().max_dimension()
    }

    /// The point with `x` and `y` exchanged (`SwapXY`).
    #[must_use]
    pub const fn swap_xy(self) -> Self {
        Self::new(self.y, self.x)
    }

    /// The point halfway between `self` and `q`: `(self + q) / 2`, coordinate by coordinate.
    #[must_use]
    pub fn midpoint(self, q: Self) -> Self {
        Self::new((self.x + q.x) * 0.5, (self.y + q.y) * 0.5)
    }

    /// The point `t` of the way from `self` to `q`: `self + (q - self) t`, exactly `self` at 0,
    /// as [`Point3::lerp`](crate::vector3d::Point3::lerp).
    #[must_use]
    pub fn lerp(self, q: Self, t: f64) -> Self {
        self + (q - self) * t
    }

    /// Whether both coordinates are finite.
    #[must_use]
    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite()
    }

    /// The order of places: by `x`, then by `y`, each by [`value_cmp`](crate::value_cmp), so equal
    /// points are level whatever the signs of their zeros. Not upstream.
    #[must_use]
    #[inline]
    pub fn value_cmp(self, o: Self) -> core::cmp::Ordering {
        crate::value_cmp(self.x, o.x).then_with(|| crate::value_cmp(self.y, o.y))
    }

    /// Upstream's tolerant equality (`operator==`) on points, as [`Vec2::approx_eq`].
    #[must_use]
    pub fn approx_eq(self, o: Self) -> bool {
        self.to_vec().approx_eq(o.to_vec())
    }

    /// Upstream's tolerant inequality (`operator!=`) on points, as [`Vec2::approx_ne`].
    #[must_use]
    pub fn approx_ne(self, o: Self) -> bool {
        self.to_vec().approx_ne(o.to_vec())
    }
}

impl From<[f64; 2]> for Vec2 {
    fn from(a: [f64; 2]) -> Self {
        Self::from_array(a)
    }
}

impl From<[f64; 2]> for Point2 {
    fn from(a: [f64; 2]) -> Self {
        Self::from_array(a)
    }
}

impl<T: Neg<Output = T>> Neg for Vec2<T> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.x, -self.y)
    }
}

impl<T: Add<Output = T>> Add for Vec2<T> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self::new(self.x + o.x, self.y + o.y)
    }
}

impl<T: Sub<Output = T>> Sub for Vec2<T> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Self::new(self.x - o.x, self.y - o.y)
    }
}

impl<T: Copy + Mul<Output = T>> Mul<T> for Vec2<T> {
    type Output = Self;
    fn mul(self, d: T) -> Self {
        Self::new(self.x * d, self.y * d)
    }
}

impl Mul<Vec2> for f64 {
    type Output = Vec2;
    fn mul(self, v: Vec2) -> Vec2 {
        Vec2::new(v.x * self, v.y * self)
    }
}

/// `operator/(v, d)`: returns `v` unchanged when `|d|` is negligible relative to
/// either component (`|d| < |c| * EFF_ZERO`), instead of dividing.
impl Div<f64> for Vec2 {
    type Output = Self;
    fn div(self, d: f64) -> Self {
        if d.abs() < self.x.abs() * EFF_ZERO {
            return self;
        }
        if d.abs() < self.y.abs() * EFF_ZERO {
            return self;
        }
        Self::new(self.x / d, self.y / d)
    }
}

impl AddAssign for Vec2 {
    fn add_assign(&mut self, o: Self) {
        self.x += o.x;
        self.y += o.y;
    }
}

impl SubAssign for Vec2 {
    fn sub_assign(&mut self, o: Self) {
        self.x -= o.x;
        self.y -= o.y;
    }
}

impl MulAssign<f64> for Vec2 {
    fn mul_assign(&mut self, d: f64) {
        self.x *= d;
        self.y *= d;
    }
}

/// A point moved by a displacement.
impl<T: Add<Output = T>> Add<Vec2<T>> for Point2<T> {
    type Output = Self;
    fn add(self, v: Vec2<T>) -> Self {
        Self::new(self.x + v.x, self.y + v.y)
    }
}

/// A point moved back by a displacement.
impl<T: Sub<Output = T>> Sub<Vec2<T>> for Point2<T> {
    type Output = Self;
    fn sub(self, v: Vec2<T>) -> Self {
        Self::new(self.x - v.x, self.y - v.y)
    }
}

/// The displacement from `o` to `self`.
impl<T: Sub<Output = T>> Sub for Point2<T> {
    type Output = Vec2<T>;
    fn sub(self, o: Self) -> Vec2<T> {
        Vec2::new(self.x - o.x, self.y - o.y)
    }
}

impl AddAssign<Vec2> for Point2 {
    fn add_assign(&mut self, v: Vec2) {
        self.x += v.x;
        self.y += v.y;
    }
}

impl SubAssign<Vec2> for Point2 {
    fn sub_assign(&mut self, v: Vec2) {
        self.x -= v.x;
        self.y -= v.y;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vector3d::{acos as sm_acos, asin as sm_asin, sqrt as sm_sqrt};

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= EFF_ZERO
    }

    /// `my_test_vector2d` (`tests/prog_test/src/smCurveTest.cpp:1758`), owned parts.
    #[test]
    fn upstream_my_test_vector2d() {
        let mut v3 = Vec2::from([1.0, 2.0]);
        assert!(close(v3.length_squared(), 5.0));
        let mut v4 = Vec2::new(3.0, 4.0);
        assert!(close(v4.length(), 5.0));
        let v5 = v4;
        v4 = -v4;
        let mut v6 = v5;
        v6 += v4;
        assert_eq!(v6, Vec2::ZERO);

        v3 = v3.normalized().unwrap().as_vec();
        assert!(close(v3.length(), 1.0));
        assert!(close(v3.dot(v3), 1.0));

        let v8 = Vec2::new(5.0, 1.0);
        let v9 = Vec2::new(1.0, 4.0);
        assert!(close(v8.to_point().distance(v9.to_point()), 5.0));
        assert!(close(v8.angle_between(v9).unwrap(), 1.1284221038181517));
        assert!(close(v9.ccw_angle_between(v8).unwrap(), 5.1547632033614343));
        assert!(close(v8.to_point().distance_squared(v4.to_point()), 89.0));
        assert!(!v8.to_point().closer_than(1.0, v9.to_point()));
        assert!(close(v8.max_dimension(), 5.0));

        let v10 = -v8;
        assert_eq!(v10 + v8, Vec2::ZERO);
        assert_eq!(v8 - v8, Vec2::ZERO);
        let mut v11 = v8 * 2.0;
        assert_eq!(v11, Vec2::new(10.0, 2.0));
        v11 *= 3.0;
        assert_eq!(v11, Vec2::new(30.0, 6.0));
        assert_eq!(v8 / 2.0, Vec2::new(2.5, 0.5));
        assert_eq!(2.0 * v8, v8 * 2.0);
        assert_eq!(v8[Axis2::X], 5.0);
        v11[Axis2::Y] = 6.0;
        assert_eq!(v11.y, 6.0);
        let mut p = Point2::new(1.0, 2.0);
        p[Axis2::X] = 3.0;
        assert_eq!(Axis2::ALL.map(|a| p[a]), [3.0, 2.0]);

        let r = v5.rotate(PI / 2.0);
        assert!(close(r.x, -4.0) && close(r.y, 3.0));
    }

    #[test]
    fn normalized_edge_cases() {
        assert_eq!(Vec2::ZERO.normalized(), None);
        assert_eq!(Vec2::new(1e-13, 0.0).normalized(), None);
        // Nearly-unit vectors are returned bit for bit.
        let n = Vec2::new(0.6, 0.8);
        assert_eq!(n.normalized().unwrap().as_vec(), n);
        assert_eq!(
            Vec2::new(0.0, -7.0).normalized().unwrap().as_vec(),
            Vec2::new(0.0, -1.0)
        );
        // Not finite: no direction. Overflowing square: scaled, so it has one.
        assert_eq!(Vec2::new(f64::NAN, 1.0).normalized(), None);
        assert_eq!(Vec2::new(f64::INFINITY, 1.0).normalized(), None);
        let big = Vec2::new(1e200, -1e200).normalized().unwrap();
        assert!((big.length() - 1.0).abs() < 1e-15 && big.x > 0.0 && big.y < 0.0);
    }

    /// A vector longer than `f64::MAX` (its `hypot` overflows) still has its direction,
    /// correctly rounded (dividing by the infinite length gave a zero "unit" vector, PF1607).
    #[test]
    fn normalized_past_f64_max_keeps_its_direction() {
        use core::f64::consts::FRAC_1_SQRT_2;
        let h = FRAC_1_SQRT_2;
        for (v, want) in [
            (Vec2::new(f64::MAX, f64::MAX), Vec2::new(h, h)),
            (Vec2::new(-f64::MAX, -f64::MAX), Vec2::new(-h, -h)),
            (Vec2::new(f64::MAX, -f64::MAX), Vec2::new(h, -h)),
        ] {
            assert!(v.length().is_infinite());
            assert_eq!(v.normalized().unwrap().as_vec(), want);
        }
        // Long, short side 1: the unit's short side is 1 / MAX, a subnormal, not lost.
        let u = Vec2::new(f64::MAX, 1.0).normalized().unwrap().as_vec();
        assert_eq!(u, Vec2::new(1.0, 1.0 / f64::MAX));
    }

    #[test]
    fn cross_perp_angle_lerp() {
        let a = Vec2::new(3.0, 4.0);
        let b = Vec2::new(-2.0, 5.0);
        assert_eq!(a.cross(b), 3.0 * 5.0 - 4.0 * -2.0);
        assert_eq!(b.cross(a), -a.cross(b));
        assert_eq!(Vec2::X.cross(Vec2::Y), 1.0);
        assert_eq!(a.perp(), Vec2::new(-4.0, 3.0));
        assert_eq!(a.perp().dot(a), 0.0);
        assert_eq!(a.cross(a.perp()), a.length_squared());
        assert_eq!(Vec2::X.angle(), 0.0);
        assert_eq!(Vec2::Y.angle(), PI / 2.0);
        assert_eq!(Vec2::new(-1.0, 0.0).angle(), PI);
        assert!(close(Vec2::new(1.0, -1.0).angle(), -PI / 4.0));
        for k in -8..=8 {
            let t = f64::from(k) * 0.37;
            let u = UnitVec2::from_angle(t).unwrap();
            assert!((u.length_squared() - 1.0).abs() <= 4.0 * f64::EPSILON);
            assert!(close(
                u.angle(),
                crate::fmath::atan2(crate::fmath::sin(t), crate::fmath::cos(t))
            ));
        }
        assert_eq!(UnitVec2::from_angle(0.0).unwrap(), UnitVec2::X);
        assert!(UnitVec2::from_angle(f64::NAN).is_none());
        assert!(UnitVec2::from_angle(f64::INFINITY).is_none());
        assert!(a.is_finite() && !Vec2::new(f64::NAN, 0.0).is_finite());
        assert!(!Vec2::new(0.0, f64::NEG_INFINITY).is_finite());
        let p = Point2::new(1.0, 2.0);
        let q = Point2::new(5.0, -2.0);
        assert_eq!(p.lerp(q, 0.0), p);
        assert_eq!(p.lerp(q, 1.0), q);
        assert_eq!(p.lerp(q, 0.25), Point2::new(2.0, 1.0));
        assert!(p.is_finite() && !Point2::new(f64::INFINITY, 0.0).is_finite());
    }

    #[test]
    fn a_direction_has_one_angle_whatever_the_signs_of_its_zeros() {
        for zero in [0.0, -0.0] {
            assert_eq!(Vec2::new(-1.0, zero).angle(), PI);
            assert_eq!(Vec2::new(1.0, zero).angle(), 0.0);
            assert_eq!(Vec2::new(zero, 1.0).angle(), PI / 2.0);
            assert_eq!(Vec2::new(zero, -1.0).angle(), -PI / 2.0);
            // no direction at all
            for x in [0.0, -0.0] {
                assert_eq!(Vec2::new(x, zero).angle(), 0.0, "{x:?} {zero:?}");
            }
        }
        // just past the half turn the angle starts again near -pi
        let past = Vec2::new(-1.0, -1e-15).angle();
        assert!(past > -PI && past < -PI + 1e-14);
        assert!(Vec2::new(-1.0, f64::NAN).angle().is_nan());
    }

    #[test]
    fn angles() {
        let x = Vec2::new(1.0, 0.0);
        let y = Vec2::new(0.0, 2.0);
        assert_eq!(x.angle_between(x).unwrap(), 0.0);
        assert_eq!(x.angle_between(-x).unwrap(), PI);
        assert!(close(x.angle_between(y).unwrap(), PI / 2.0));
        assert!(close(x.ccw_angle_between(y).unwrap(), PI / 2.0));
        assert!(close(y.ccw_angle_between(x).unwrap(), 1.5 * PI));
        assert_eq!(x.ccw_angle_between(x).unwrap(), 0.0);
        // Tiny negative cross product snaps to 0 or PI.
        assert_eq!(x.ccw_angle_between(Vec2::new(1.0, -1e-13)).unwrap(), 0.0);
        assert_eq!(x.ccw_angle_between(Vec2::new(-1.0, -1e-13)).unwrap(), PI);
        assert!(x.angle_between(Vec2::ZERO).is_err());
        assert!(Vec2::ZERO.ccw_angle_between(x).is_err());
    }

    #[test]
    fn a_clockwise_gap_still_snaps_when_its_cross_rounds_to_zero() {
        let a = Vec2::new(1e-10, 0.0);
        let b = Vec2::new(1e-10, -1e-314);
        assert_eq!(a.cross(b), 0.0);
        let gap = a.angle_between(b).unwrap();
        assert!(gap > 0.0);
        assert_eq!(a.ccw_angle_between(b).unwrap(), 0.0);
        assert_eq!(b.ccw_angle_between(a).unwrap(), gap);
    }

    #[test]
    fn clockwise_turns_wrap_only_when_the_difference_rounds_to_a_full_turn() {
        let x = Vec2::new(1e4, 0.0);
        assert_eq!(x.ccw_angle_between(Vec2::new(1e4, -3e-12)).unwrap(), 0.0);
        // Above the snap threshold, straddle half an ulp of a full turn.
        let turn = 2.0 * PI;
        let r = 16384.0;
        let half = r * (turn - turn.next_down()) / 2.0;
        let angle = |y: f64| {
            Vec2::new(r, 0.0)
                .ccw_angle_between(Vec2::new(r, -y))
                .unwrap()
        };
        assert_eq!(angle(half.next_down()), 0.0);
        assert_eq!(angle(half), 0.0);
        assert_eq!(angle(half.next_up()), turn.next_down());
        // Neither the signed cross nor its two products fit before scaling.
        let a = Vec2::new(1e200, 1e200);
        let b = Vec2::new(2e200, 1e200);
        assert!(a.ccw_angle_between(b).unwrap() > PI);
        assert!(b.ccw_angle_between(a).unwrap() < PI);
    }

    #[test]
    fn division_guard_and_comparisons() {
        let v = Vec2::new(1.0, 2.0);
        assert_eq!(v / 1e-13, v);
        assert_eq!(v / 2.0, Vec2::new(0.5, 1.0));
        assert!((Vec2::ZERO / 0.0).x.is_nan());
        assert!(v.approx_eq(Vec2::new(1.0 + 1e-13, 2.0)));
        assert!(!v.approx_ne(Vec2::new(1.0 + 1e-13, 2.0)));
        assert!(v.approx_ne(Vec2::new(1.0 + 1e-10, 2.0)));
        let nan = Vec2::new(f64::NAN, 0.0);
        assert!(!v.approx_eq(nan) && !v.approx_ne(nan));
        let p = v.to_point();
        assert!(p.closer_than(0.0, p));
        assert!(!p.closer_than(-1.0, p));
        assert_eq!(p + Vec2::new(1.0, 1.0) - p, Vec2::new(1.0, 1.0));
    }

    #[test]
    fn misc() {
        let mut v = Vec2::new(1.0, 2.0);
        assert_eq!(v.swap_xy(), Vec2::new(2.0, 1.0));
        v -= Vec2::new(1.0, 1.0);
        assert_eq!(v, Vec2::new(0.0, 1.0));
        assert!(v.is_zero(1.5));
        assert!(!v.is_zero(EFF_ZERO));
        assert_eq!(Vec2::from_xy(Vec3::new(1.0, 2.0, 3.0)), Vec2::new(1.0, 2.0));
        assert_eq!(Vec2::new(-3.0, 3.0).max_dimension(), 3.0);
        assert_eq!(sm_sqrt(-1.0), 0.0);
        assert_eq!(sm_sqrt(-0.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(sm_acos(1.5), 0.0);
        assert_eq!(sm_asin(-1.5), -PI / 2.0);
        assert!(Vec2::new(f64::NAN, 0.0).length().is_nan());
    }
}
