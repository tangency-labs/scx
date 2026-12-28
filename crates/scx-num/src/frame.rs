// Written for solidcorex. Apache-2.0.
//! A placement: an origin and a right-handed orthonormal basis.
//!
//! Every placed analytic kind (plane, cylinder, cone, sphere, torus, circle, ellipse) is a
//! [`Frame`] plus its sizes. The frame stores its origin, its x axis and its z axis (the kind's
//! axis); y is derived as `z × x`, so the basis is right-handed by construction and no
//! left-handed frame can be stored.
//!
//! | Rust                 | Upstream                                                    |
//! |----------------------|-------------------------------------------------------------|
//! | [`Frame`]            | `SmAxis2Placement3d` (location, axis, ref direction)         |
//! | [`Frame::new`]       | its constructor from a location, axis and ref direction     |
//! | [`Frame::from_axes`] | none: the stored axes taken back as they are (a record)     |
//! | [`Frame::to_affine`] | `GetTransform` (local to world)                              |
//! | [`Frame::transformed`] | `Transform`, with the handedness returned as a [`Sense`] |
//! | [`Frame2`]           | `SmAxis2Placement2d` (location, ref direction)              |
//!
//! Deviations:
//! - The axes are unit and orthogonal by construction: [`Frame::new`] refuses an axis or a
//!   reference direction with no direction, or a reference direction along the axis, where
//!   upstream stores what it is given.
//! - A map that reverses orientation (a mirror) gives a right-handed frame and
//!   [`Sense::Reversed`] (research 63 D14): the images of x and y are kept, so a kind's
//!   `(u, v)` map is unchanged, and the image of z is the reverse of the stored z. The kind
//!   carries the sense and evaluates with the axis `sense · z`.

use core::fmt;

use crate::error::ErrorKind;
use crate::interval::Ivl;
use crate::math::{Affine, EFF_ZERO, square_range};
use crate::vector2d::{Point2, UnitVec2, Vec2};
use crate::vector3d::{Point3, UnitVec3, Vec3};

/// Whether a placed kind runs with its frame or against it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Sense {
    /// Along the frame's z axis.
    #[default]
    Forward,
    /// Against the frame's z axis: the image of a forward kind under a mirror.
    Reversed,
}

impl Sense {
    /// The other sense.
    #[must_use]
    pub const fn reversed(self) -> Self {
        match self {
            Self::Forward => Self::Reversed,
            Self::Reversed => Self::Forward,
        }
    }

    /// `1.0` for [`Sense::Forward`], `-1.0` for [`Sense::Reversed`].
    #[must_use]
    pub const fn sign(self) -> f64 {
        match self {
            Self::Forward => 1.0,
            Self::Reversed => -1.0,
        }
    }
}

/// How far from unit length, and from square to each other, [`Frame::from_axes`] and
/// [`Frame2::from_axis`] take an axis to be: `|a · a - 1|` and `|x · z|` at most this.
///
/// Eight ulps of 1. The axes [`Frame::new`] and [`Frame2::new`] build are within 2.5 ulps of
/// unit and 1 ulp of square (measured over 200 000 random frames at scales `1e-10` to `1e9`,
/// half of them mapped by random affine maps); [`Frame::transformed`] keeps a scaled image as
/// it is only within this same tolerance (`IMAGE_SQUARE`). So every frame they build passes;
/// an axis off by more than rounding does not.
pub const AXIS_TOLERANCE: f64 = 8.0 * f64::EPSILON;

/// Why axes given as they are make no frame ([`Frame::from_axes`], [`Frame2::from_axis`]).
/// Each is [`ErrorKind::Refused`]: the axes are the caller's.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FrameError {
    /// A coordinate of the origin or an axis is infinite or NaN.
    NotFinite,
    /// An axis is not unit: `|a · a - 1|` is over [`AXIS_TOLERANCE`].
    NotUnit {
        /// Which axis.
        axis: FrameAxis,
        /// Its squared length, `a · a`.
        length_squared: f64,
    },
    /// The axes are not square: `|x · z|` is over [`AXIS_TOLERANCE`].
    NotSquare {
        /// `x · z`.
        dot: f64,
    },
}

/// A stored axis of a frame.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum FrameAxis {
    /// The x axis.
    X,
    /// The z axis.
    Z,
}

impl FrameError {
    /// What the caller does next: [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite => "frame_not_finite",
            Self::NotUnit { .. } => "frame_not_unit",
            Self::NotSquare { .. } => "frame_not_square",
        }
    }
}

impl fmt::Display for FrameError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite => f.write_str("a frame's origin or axis is not finite"),
            Self::NotUnit {
                axis,
                length_squared,
            } => {
                let axis = match axis {
                    FrameAxis::X => "x",
                    FrameAxis::Z => "z",
                };
                write!(
                    f,
                    "a frame's {axis} axis is not unit (squared length {length_squared})"
                )
            }
            Self::NotSquare { dot } => write!(f, "a frame's axes are not square (x · z = {dot})"),
        }
    }
}

impl std::error::Error for FrameError {}

/// `a · a` within [`AXIS_TOLERANCE`] of 1.
fn unit(axis: FrameAxis, length_squared: f64) -> Result<(), FrameError> {
    if (length_squared - 1.0).abs() <= AXIS_TOLERANCE {
        Ok(())
    } else {
        Err(FrameError::NotUnit {
            axis,
            length_squared,
        })
    }
}

/// The least length of the part of a unit hint square to a unit axis that [`Frame::toward_y`]
/// takes: the remainder `v - d (v · d)` is off by at most a few ulps (the product and the
/// difference, each a unit's ulp, and the two unit vectors' own rounding), 8 ulps over
/// them; twice that is kept clear of it.
pub const FRAME_LEAN: f64 = 16.0 * f64::EPSILON;

/// An origin and a right-handed orthonormal basis: x and z stored, `y = z × x`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Frame {
    origin: Point3,
    x: UnitVec3,
    z: UnitVec3,
}

impl Frame {
    /// The world frame: the origin and the X, Y and Z axes.
    pub const WORLD: Self = Self {
        origin: Point3::new(0.0, 0.0, 0.0),
        x: UnitVec3::X,
        z: UnitVec3::Z,
    };

    /// The frame at `origin` with axis `z`, its x axis the part of `x_hint` square to `z`.
    /// `None` when `origin` is not finite, when `z` or `x_hint` has no direction
    /// ([`Vec3::normalized`]), or when `x_hint` lies along `z` (its part square to `z` has no
    /// direction).
    #[must_use]
    pub fn new(origin: Point3, z: Vec3, x_hint: Vec3) -> Option<Self> {
        if !(origin.x.is_finite() && origin.y.is_finite() && origin.z.is_finite()) {
            return None;
        }
        // `MakeUnitOrthoVectors(z, x_hint)` without its arbitrary pick: y = z × x_hint made
        // unit, then x = y × z.
        let [z, x, _] = z.unit_ortho_toward(x_hint)?;
        Some(Self { origin, x, z })
    }

    /// The frame at `origin` with axis `z`, its x axis toward the first of `hints` that does
    /// not lie along `z`: the hint is chosen from the directions alone, before the frame is
    /// built, by the test [`Frame::new`] makes, so the frame is the one `Frame::new` gives
    /// for that hint. Callers list their own reference first and the world axes after it,
    /// for an axis that may run along the reference. `None` when `origin` is not finite,
    /// `z` has no direction, or every hint lies along `z`.
    #[must_use]
    pub fn toward_first(origin: Point3, z: Vec3, hints: &[Vec3]) -> Option<Self> {
        if !origin.is_finite() {
            return None;
        }
        let [z, x, _] = hints.iter().find_map(|&h| z.unit_ortho_toward(h))?;
        Some(Self { origin, x, z })
    }

    /// The frame at `origin` with axis `z` and its y axis along the part of `y_hint` square
    /// to `z` (the pin's `Transform::frame_axes`, #22066): `z` and `y_hint` are made unit
    /// first, at any finite length (nothing is squared before it is scaled), `x` is the unit
    /// cross product of that part with `z`, and [`Frame::y`] is `z × x`. So `x`, `y` and `z`
    /// are unit and square within a few ulps for any `y_hint` taken. `None` when a
    /// coordinate is not finite, `z` or `y_hint` has no length, or the part of the unit
    /// `y_hint` square to `z` is no longer than its own rounding ([`FRAME_LEAN`]): `y` would
    /// then follow the rounding, not `y_hint`. Otherwise `y` is off that part by about
    /// `4ε / sin`, `sin` the sine of the angle between `y_hint` and `z`.
    #[must_use]
    pub fn toward_y(origin: Point3, z: Vec3, y_hint: Vec3) -> Option<Self> {
        if !origin.is_finite() {
            return None;
        }
        let (_, d) = z.length_and_unit()?;
        let (_, v) = y_hint.length_and_unit()?;
        let (square, y) = (*v - *d * v.dot(*d)).length_and_unit()?;
        if square <= FRAME_LEAN {
            return None;
        }
        let (_, x) = y.cross(*d).length_and_unit()?;
        Some(Self { origin, x, z: d })
    }

    /// The frame at `origin` with the axes `x` and `z` exactly as given, bit for bit: the
    /// inverse of [`Frame::origin`], [`Frame::x`] and [`Frame::z`], for a record. Nothing is
    /// normalized ([`Frame::new`] rounds its axes again, so it does not give a frame back to
    /// the bit); the axes are checked instead.
    ///
    /// # Errors
    ///
    /// [`FrameError::NotFinite`] for a coordinate that is not finite;
    /// [`FrameError::NotUnit`] for an axis not unit and [`FrameError::NotSquare`] for axes
    /// not square, each within [`AXIS_TOLERANCE`].
    pub fn from_axes(origin: Point3, x: Vec3, z: Vec3) -> Result<Self, FrameError> {
        if !(origin.is_finite() && x.is_finite() && z.is_finite()) {
            return Err(FrameError::NotFinite);
        }
        // The same sums as `transformed`'s exact path, so every frame it keeps passes.
        unit(FrameAxis::X, x.length_squared())?;
        unit(FrameAxis::Z, z.length_squared())?;
        let dot = x.dot(z);
        if dot.abs() > AXIS_TOLERANCE {
            return Err(FrameError::NotSquare { dot });
        }
        Ok(Self {
            origin,
            x: UnitVec3::kept(x),
            z: UnitVec3::kept(z),
        })
    }

    /// The origin.
    #[must_use]
    pub const fn origin(&self) -> Point3 {
        self.origin
    }

    /// The x axis: where a kind's angle parameter starts.
    #[must_use]
    pub const fn x(&self) -> UnitVec3 {
        self.x
    }

    /// The y axis, `z × x`.
    #[must_use]
    pub fn y(&self) -> UnitVec3 {
        self.z.cross_square(self.x)
    }

    /// The z axis: a kind's axis or normal.
    #[must_use]
    pub const fn z(&self) -> UnitVec3 {
        self.z
    }

    /// The frame turned half a turn about its x axis: the origin and x kept, y and z
    /// negated. Exact: no axis is rounded, and [`Frame::y`] of the result is the negated y
    /// to the bit.
    #[must_use]
    pub fn half_turn_about_x(&self) -> Self {
        Self {
            origin: self.origin,
            x: self.x,
            z: -self.z,
        }
    }

    /// The frame turned half a turn about its y axis: the origin and y kept, x and z
    /// negated. Exact, as [`Frame::half_turn_about_x`].
    #[must_use]
    pub fn half_turn_about_y(&self) -> Self {
        Self {
            origin: self.origin,
            x: -self.x,
            z: -self.z,
        }
    }

    /// The world point at frame coordinates `local`: `origin + x lx + y ly + z lz`. A local
    /// z of 0 is a point of the frame's xy plane; the z is the height above it.
    #[must_use]
    pub fn to_world(&self, local: Point3) -> Point3 {
        self.origin + self.dir_to_world(local.to_vec())
    }

    /// The world vector with frame components `local`: `x lx + y ly + z lz`.
    #[must_use]
    pub fn dir_to_world(&self, local: Vec3) -> Vec3 {
        *self.x * local.x + *self.y() * local.y + *self.z * local.z
    }

    /// The frame coordinates of the world point `p`: its offsets from the origin along x, y
    /// and z (the z is its height above the xy plane). The inverse of [`Frame::to_world`],
    /// since the axes are orthonormal.
    #[must_use]
    pub fn to_local(&self, p: Point3) -> Point3 {
        self.dir_to_local(p - self.origin).to_point()
    }

    /// Enclose the local coordinates of `p` when the frame is a signed
    /// permutation of the coordinate axes. A component equal to the point
    /// interval zero then certifies equality in that coordinate, without
    /// a rounded dot product. Returns `None` for a tilted frame or any
    /// offset that has no finite enclosure.
    #[must_use]
    pub fn signed_axis_offsets(&self, p: Point3) -> Option<Vec3<Ivl>> {
        let c = self.origin;
        let component = |axis: UnitVec3| {
            let d = match axis.as_vec().to_array() {
                [1., 0., 0.] => Ivl::difference(p.x, c.x),
                [-1., 0., 0.] => Ivl::difference(c.x, p.x),
                [0., 1., 0.] => Ivl::difference(p.y, c.y),
                [0., -1., 0.] => Ivl::difference(c.y, p.y),
                [0., 0., 1.] => Ivl::difference(p.z, c.z),
                [0., 0., -1.] => Ivl::difference(c.z, p.z),
                _ => return None,
            };
            d.is_finite().then_some(d)
        };
        Some(Vec3::new(
            component(self.x())?,
            component(self.y())?,
            component(self.z())?,
        ))
    }

    /// The frame components of the world vector `v`: its dot products with x, y and z.
    #[must_use]
    pub fn dir_to_local(&self, v: Vec3) -> Vec3 {
        Vec3::new(v.dot(*self.x), v.dot(*self.y()), v.dot(*self.z))
    }

    /// The same axes with the origin moved `d` along z. `None` when the new origin is not
    /// finite.
    #[must_use]
    pub fn offset(&self, d: f64) -> Option<Self> {
        let origin = self.origin + *self.z * d;
        origin.is_finite().then_some(Self { origin, ..*self })
    }

    /// The frame turned by `angle` radians about its z axis, x towards y: the origin and z
    /// kept. `None` for an angle that is not finite.
    #[must_use]
    pub fn turned(&self, angle: f64) -> Option<Self> {
        let to = UnitVec2::from_angle(angle)?;
        Self::new(self.origin, *self.z, *self.x * to.x + *self.y() * to.y)
    }

    /// The map from frame coordinates to world coordinates: the X, Y and Z axes to x, y and
    /// z, the origin to [`Frame::origin`].
    #[must_use]
    pub fn to_affine(&self) -> Affine {
        Affine::from_axes(*self.x, *self.y(), *self.z, self.origin)
    }

    /// The frame `a` maps this one to, and whether `a` reverses orientation.
    ///
    /// The image's origin is the image of the origin, its x axis the direction of the image
    /// of x, and its xy plane the image of the xy plane; its z is that plane's right-handed
    /// normal. Where `a` reverses orientation (its linear part has a negative determinant,
    /// as a mirror's has) the image of z points against that normal, and the sense is
    /// [`Sense::Reversed`]. For a rigid map the image frame's axes are the images of the
    /// axes, z reversed under a mirror; a map that is not a similarity changes the angles in
    /// the plane, which the kind accounts for (research 63, 3.2).
    ///
    /// `None` when the image is not finite or `a` flattens the frame (its linear part is
    /// singular on the frame's axes). While the images are normal numbers the scale of `a` does
    /// not matter to their products: where these are too small or too large, the images over their
    /// largest coordinate take their place. The images have to pass the tests for a direction as
    /// well, and near those tests' floor the scale can decide whether there is a frame. Where the triple product of these is less than
    /// [`EFF_ZERO`], `a` is almost singular: it has a frame only where the images as they are
    /// give one, and the sense can follow the rounding.
    ///
    /// Where the map keeps the axes square (a similarity, or any map whose image of z is
    /// square to the image plane), the axes are the images scaled back by their own stretch,
    /// `x' = A x · |x| / |A x|` and `z' = ±A z · |z| / |A z|`, kept as they are when they are
    /// unit and square to 8 roundings. Under a map whose matrix is exact (a
    /// scale by a power of two, a mirror in a coordinate plane, a quarter turn about a
    /// coordinate axis) these are exact, so the map and its inverse give the frame back to the
    /// bit. A scale by any positive number keeps the axes to the bit: its matrix is that number
    /// times the identity, exactly. Otherwise z is made again from `A x × A y` and normalised.
    #[must_use]
    pub fn transformed(&self, a: &Affine) -> Option<(Self, Sense)> {
        let ax = a.apply_vec(*self.x);
        let ay = a.apply_vec(*self.y());
        let az = a.apply_vec(*self.z);
        let normal = ax.cross(ay);
        let origin = a.apply(self.origin);
        let side = az.dot(normal);
        // The product of three images can leave the range of `f64` where the images do not,
        // and its sign is then lost.
        let side = if side.abs() > 1e-100 && side.abs() < 1e100 {
            side
        } else {
            scaled_images(ax, ay, az).map_or(side, |(_, _, sense)| sense.sign())
        };
        let sense = if side > 0.0 {
            Sense::Forward
        } else if side < 0.0 {
            Sense::Reversed
        } else {
            // z maps into the image plane (or the image is not finite).
            return None;
        };
        // A positive multiple of the identity turns neither axis, and a matrix is one here only
        // where every entry is exact. Dividing a scaled axis by its measured length can still
        // change it by a rounding, enough to move a seam whose angle is carried only between
        // equal frames.
        let k = a.x_axis().x;
        if k > 0.0
            && a.x_axis() == Vec3::X * k
            && a.y_axis() == Vec3::Y * k
            && a.z_axis() == Vec3::Z * k
            && origin.is_finite()
        {
            return Some((Self { origin, ..*self }, sense));
        }
        if let Some(frame) = self.square_image(origin, ax, ay, az, sense) {
            return Some((frame, sense));
        }
        if let Some(frame) = Self::new(origin, normal, ax) {
            return Some((frame, sense));
        }
        // `new` takes no axis shorter than `EFF_ZERO`, and `normal` is as long as the square
        // of the scale.
        let (x, normal, sense) = scaled_images(ax, ay, az)?;
        Some((Self::new(origin, normal, x)?, sense))
    }

    /// [`Frame::transformed`]'s exact path: the images of x and z scaled back by their own
    /// stretch, z's sign the sense's. `None` where the image is not finite, or where the
    /// result is not unit and square to [`IMAGE_SQUARE`] roundings or `A y` leaves its plane
    /// by more (the map is not square on the axes), and the caller normalises instead.
    fn square_image(
        &self,
        origin: Point3,
        ax: Vec3,
        ay: Vec3,
        az: Vec3,
        sense: Sense,
    ) -> Option<Self> {
        // Lengths summed in any order, so a signed permutation's stretch is exact too.
        let x = ax * (self.x.length_any_order() / ax.length_any_order());
        let z = az * (sense.sign() * self.z.length_any_order() / az.length_any_order());
        let tol = IMAGE_SQUARE;
        // An infinite length would let any z pass for square to `A y`: past the range of its
        // square, `A y` is taken smaller.
        let ay = if ay.length_squared().is_finite() {
            ay
        } else {
            ay * square_range(&[ay])
        };
        let across = ay.length();
        let fits = origin.is_finite()
            && x.is_finite()
            && z.is_finite()
            && (x.length_squared() - 1.0).abs() <= tol
            && (z.length_squared() - 1.0).abs() <= tol
            && x.dot(z).abs() <= tol
            && across.is_finite()
            && ay.dot(z).abs() <= tol * across;
        fits.then_some(Self {
            origin,
            x: UnitVec3::kept(x),
            z: UnitVec3::kept(z),
        })
    }
}

/// The images of the axes over the largest coordinate of the three: that of x, its cross
/// product with that of y, and the side of this product that the image of z is on. `None`
/// where the triple product is less than [`EFF_ZERO`], or is NaN. One size for the three keeps
/// an image that is only the rounding of the others small, so it gives no direction.
#[cold]
fn scaled_images(ax: Vec3, ay: Vec3, az: Vec3) -> Option<(Vec3, Vec3, Sense)> {
    let size = ax
        .max_dimension()
        .max(ay.max_dimension())
        .max(az.max_dimension());
    let x = ax / size;
    let normal = x.cross(ay / size);
    let side = (az / size).dot(normal);
    if side >= EFF_ZERO {
        Some((x, normal, Sense::Forward))
    } else if side <= -EFF_ZERO {
        Some((x, normal, Sense::Reversed))
    } else {
        None
    }
}

/// The roundings within which [`Frame::transformed`] keeps the scaled images of the axes as
/// they are: each unit, and square to the other and to the image of y.
const IMAGE_SQUARE: f64 = AXIS_TOLERANCE;

/// A placement in the plane: an origin and a unit x axis, `y` its quarter turn
/// counter-clockwise, so the basis is right-handed (counter-clockwise) by construction. A
/// placed 2-D kind (circle, ellipse) runs clockwise by carrying [`Sense::Reversed`].
///
/// Upstream: `SmAxis2Placement2d` (location, ref direction).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Frame2 {
    origin: Point2,
    x: UnitVec2,
}

impl Frame2 {
    /// The world frame of the plane: the origin and the X and Y axes.
    pub const WORLD: Self = Self {
        origin: Point2::ORIGIN,
        x: UnitVec2::X,
    };

    /// The frame at `origin` with x axis the direction of `x`. `None` when `origin` is not
    /// finite or `x` has no direction ([`Vec2::normalized`]).
    #[must_use]
    pub fn new(origin: Point2, x: Vec2) -> Option<Self> {
        if !(origin.x.is_finite() && origin.y.is_finite()) {
            return None;
        }
        Some(Self {
            origin,
            x: x.normalized()?,
        })
    }

    /// The frame at `origin` with the axis `x` exactly as given, bit for bit, as
    /// [`Frame::from_axes`].
    ///
    /// # Errors
    ///
    /// [`FrameError::NotFinite`] for a coordinate that is not finite;
    /// [`FrameError::NotUnit`] for an axis not unit within [`AXIS_TOLERANCE`].
    pub fn from_axis(origin: Point2, x: Vec2) -> Result<Self, FrameError> {
        if ![origin.x, origin.y, x.x, x.y].iter().all(|c| c.is_finite()) {
            return Err(FrameError::NotFinite);
        }
        unit(FrameAxis::X, x.dot(x))?;
        Ok(Self {
            origin,
            x: UnitVec2::kept(x),
        })
    }

    /// The same axes at `origin`, x kept to the bit. `None` when `origin` is not finite.
    #[must_use]
    pub fn moved_to(&self, origin: Point2) -> Option<Self> {
        (origin.x.is_finite() && origin.y.is_finite()).then_some(Self { origin, x: self.x })
    }

    /// The origin.
    #[must_use]
    pub const fn origin(&self) -> Point2 {
        self.origin
    }

    /// The x axis: where a kind's angle parameter starts.
    #[must_use]
    pub const fn x(&self) -> UnitVec2 {
        self.x
    }

    /// The y axis, x turned a quarter counter-clockwise.
    #[must_use]
    pub const fn y(&self) -> UnitVec2 {
        self.x.perp()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hash::Rng;

    const TIGHT: f64 = 8.0 * f64::EPSILON;

    #[test]
    fn signed_axis_offsets_distinguish_alignment_from_roundoff() {
        let frame = Frame::from_axes(Point3::new(1.5, 1.5, 2.2), -Vec3::Z, -Vec3::Y).unwrap();
        let p = Point3::new(1.5, 1.5, 2.125);
        let d = frame.signed_axis_offsets(p).unwrap();
        assert_eq!(d.x, Ivl::difference(2.2, 2.125));
        assert_eq!(d.y, Ivl::from(0.));
        assert_eq!(d.z, Ivl::from(0.));
        let off = frame
            .signed_axis_offsets(Point3::new(p.x.next_up(), p.y, p.z))
            .unwrap();
        assert!(off.y.lo > 0.);
        let tilt = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(1., 1e-16, 0.)).unwrap();
        assert!(tilt.signed_axis_offsets(p).is_none());
        let far = Frame::from_axes(Point3::new(-f64::MAX, 0., 0.), Vec3::X, Vec3::Z).unwrap();
        assert!(
            far.signed_axis_offsets(Point3::new(f64::MAX, 0., 0.))
                .is_none()
        );
        let tiny = Frame::WORLD
            .signed_axis_offsets(Point3::new(f64::from_bits(1), 0., 0.))
            .unwrap();
        assert!(tiny.x.lo > 0.);
    }

    #[test]
    fn to_world_and_to_local_undo_each_other() {
        let mut r = Rng::new(95);
        for _ in 0..64 {
            let f = Frame::new(v(&mut r, 50.0).to_point(), v(&mut r, 1.0), v(&mut r, 1.0)).unwrap();
            let local = v(&mut r, 20.0).to_point();
            let world = f.to_world(local);
            let back = f.to_local(world);
            assert!(back.distance(local) <= 1e-13 * 100.0, "{back:?} {local:?}");
            // The same map as the frame's affine map.
            assert!(world.distance(f.to_affine().apply(local)) <= 1e-13 * 100.0);
            let d = v(&mut r, 3.0);
            assert!((f.dir_to_local(f.dir_to_world(d)) - d).length() <= 1e-14 * 10.0);
            // The local z is the height above the xy plane.
            assert!((local.z - world.distance_along(f.origin(), *f.z())).abs() <= 1e-12);
        }
        let f = Frame::new(Point3::new(1.0, 2.0, 3.0), Vec3::Z, Vec3::X).unwrap();
        assert_eq!(
            f.to_world(Point3::new(4.0, 5.0, 6.0)),
            Point3::new(5.0, 7.0, 9.0)
        );
        assert_eq!(
            f.to_local(Point3::new(5.0, 7.0, 9.0)),
            Point3::new(4.0, 5.0, 6.0)
        );
    }

    /// The pin's `a_directions_sketch_parts_are_its_parts_along_the_axes` (#32724): a direction's
    /// parts do not depend on where the frame is, and the normal has none along x and y.
    #[test]
    fn a_directions_parts_are_its_parts_along_the_axes() {
        let level = Frame::new(Point3::new(5.0, 6.0, 7.0), Vec3::Z, Vec3::X).unwrap();
        let d = Vec3::new(3.0, 4.0, 9.0);
        assert_eq!(level.dir_to_local(d), d);
        let tilted = Frame::new(
            Point3::new(-2.0, 1.0, 4.0),
            Vec3::new(0.0, -1.0, 1.0),
            Vec3::X,
        )
        .unwrap();
        let (a, b) = (Point3::new(1.0, 2.0, 3.0), Point3::new(-4.0, 8.0, 0.5));
        let between = tilted.to_local(b) - tilted.to_local(a);
        assert!((tilted.dir_to_local(b - a) - between).length() <= 1e-12);
        let up = tilted.dir_to_local(tilted.z() * 9.0);
        assert!((up - Vec3::Z * 9.0).length() <= 1e-12, "{up:?}");
    }

    #[test]
    fn offset_moves_the_origin_along_z_and_keeps_the_axes() {
        let f = Frame::new(
            Point3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, -2.0),
            Vec3::Y,
        )
        .unwrap();
        let g = f.offset(3.0).unwrap();
        assert_eq!(g.origin(), Point3::new(1.0, 0.0, -3.0));
        assert_eq!((g.x(), g.z()), (f.x(), f.z()));
        assert_eq!(f.offset(0.0), Some(f));
        assert!(f.offset(f64::INFINITY).is_none());
        assert!(f.offset(f64::NAN).is_none());
    }

    fn v(r: &mut Rng, s: f64) -> Vec3 {
        Vec3::new(
            r.next_signed_unit() * s,
            r.next_signed_unit() * s,
            r.next_signed_unit() * s,
        )
    }
    fn p(r: &mut Rng, s: f64) -> Point3 {
        let a = v(r, s);
        Point3::new(a.x, a.y, a.z)
    }
    fn near(a: Vec3, b: Vec3, tol: f64) -> bool {
        (a - b).length() <= tol
    }
    fn near_p(a: Point3, b: Point3, tol: f64) -> bool {
        near(Vec3::new(a.x - b.x, a.y - b.y, a.z - b.z), Vec3::ZERO, tol)
    }
    /// Unit, square and right-handed axes.
    fn orthonormal(f: &Frame) -> bool {
        let (x, y, z) = (*f.x(), *f.y(), *f.z());
        [x, y, z].iter().all(|a| (a.length() - 1.0).abs() <= TIGHT)
            && x.dot(y).abs() <= TIGHT
            && y.dot(z).abs() <= TIGHT
            && z.dot(x).abs() <= TIGHT
            && near(x.cross(y), z, 4.0 * TIGHT)
    }
    fn random_frame(r: &mut Rng) -> Frame {
        loop {
            if let Some(f) = Frame::new(p(r, 100.0), v(r, 1.0), v(r, 1.0)) {
                return f;
            }
        }
    }

    #[test]
    fn world_frame_is_the_identity_map() {
        let f = Frame::WORLD;
        assert_eq!(*f.y(), Vec3::Y);
        assert_eq!(f.to_affine(), Affine::IDENTITY);
        assert_eq!(
            Frame::new(Point3::ORIGIN, Vec3::Z * 3.0, Vec3::X * 0.5),
            Some(f)
        );
    }

    #[test]
    fn new_takes_the_hint_square_to_the_axis() {
        let f = Frame::new(
            Point3::new(1.0, 2.0, 3.0),
            Vec3::Z,
            Vec3::new(1.0, 1.0, 5.0),
        )
        .unwrap();
        assert!(near(
            *f.x(),
            Vec3::new(1.0, 1.0, 0.0) / 2.0_f64.sqrt(),
            TIGHT
        ));
        assert!(near(
            *f.y(),
            Vec3::new(-1.0, 1.0, 0.0) / 2.0_f64.sqrt(),
            TIGHT
        ));
        assert_eq!(*f.z(), Vec3::Z);
        assert_eq!(f.origin(), Point3::new(1.0, 2.0, 3.0));
    }

    #[test]
    fn new_refuses_what_has_no_frame() {
        let o = Point3::ORIGIN;
        assert_eq!(Frame::new(o, Vec3::ZERO, Vec3::X), None, "no axis");
        assert_eq!(Frame::new(o, Vec3::Z, Vec3::ZERO), None, "no hint");
        assert_eq!(
            Frame::new(o, Vec3::Z, Vec3::Z * -2.0),
            None,
            "hint along the axis"
        );
        assert_eq!(Frame::new(o, Vec3::new(f64::NAN, 0.0, 1.0), Vec3::X), None);
        assert_eq!(
            Frame::new(Point3::new(f64::INFINITY, 0.0, 0.0), Vec3::Z, Vec3::X),
            None
        );
        // A hint shorter than `Vec3::normalized` takes for a direction gives no frame; a
        // short or huge one above that is still a direction.
        assert_eq!(Frame::new(o, Vec3::Z, Vec3::X * 1e-300), None);
        assert!(Frame::new(o, Vec3::Z, Vec3::X * 1e-9).is_some());
        assert!(Frame::new(o, Vec3::Z * 1e300, Vec3::X * 1e300).is_some());
    }

    /// Property: every frame `new` builds is orthonormal and right-handed, its x lies in the
    /// plane of z and the hint on the hint's side, and `to_affine` maps the unit axes to it.
    #[test]
    fn new_frames_are_orthonormal_and_right_handed() {
        let mut r = Rng::new(0xf4a3_e001);
        let mut built = 0;
        for i in 0..20_000 {
            // Scales 1e-10 .. 1e190: above the length `normalized` takes for a direction.
            let s = crate::fmath::powf(10.0, r.next_f64() * 200.0 - 10.0);
            let (o, z, h) = (
                p(&mut r, 1e3),
                v(&mut r, s),
                v(&mut r, if i % 2 == 0 { s } else { 1.0 }),
            );
            let Some(f) = Frame::new(o, z, h) else {
                continue;
            };
            built += 1;
            assert!(orthonormal(&f), "{f:?}");
            let hn = *h.normalized().unwrap();
            assert!(f.x().dot(hn) >= -TIGHT, "x on the hint's side");
            assert!(f.y().dot(hn).abs() <= 4.0 * TIGHT, "hint in the xz plane");
            let a = f.to_affine();
            assert_eq!(a.apply(Point3::ORIGIN), o);
            assert_eq!(a.apply_vec(Vec3::X), *f.x());
            assert_eq!(a.apply_vec(Vec3::Z), *f.z());
        }
        assert!(built > 19_000, "{built}");
    }

    /// Property: a rotation and translation carry a frame to the frame of the images, with
    /// the sense kept: mapping the frame's local point equals mapping its image.
    #[test]
    fn rigid_maps_carry_the_frame() {
        let mut r = Rng::new(0xf4a3_e002);
        for _ in 0..2_000 {
            let f = random_frame(&mut r);
            let rot = Affine::rotation(p(&mut r, 50.0), v(&mut r, 1.0), r.next_signed_unit() * 7.0);
            let Ok(rot) = rot else { continue };
            let a = Affine::translation(v(&mut r, 20.0)) * rot;
            let (g, sense) = f.transformed(&a).unwrap();
            assert_eq!(sense, Sense::Forward);
            assert!(orthonormal(&g));
            let (lhs, rhs) = (a * f.to_affine(), g.to_affine());
            for q in [Vec3::X, Vec3::Y, Vec3::Z, Vec3::new(3.0, -2.0, 5.0)] {
                assert!(near(lhs.apply_vec(q), rhs.apply_vec(q), 1e-13), "{q:?}");
            }
            assert!(near_p(
                lhs.apply(Point3::ORIGIN),
                rhs.apply(Point3::ORIGIN),
                1e-11
            ));
        }
    }

    /// Property (D14): a mirror gives a right-handed frame and the reversed sense. The images
    /// of x and y are kept, so the `(u, v)` map is unchanged, and the stored z is the reverse
    /// of the image of z: `mirror ∘ F` is `G ∘ (u, v, w) ↦ (u, v, -w)`.
    #[test]
    fn mirror_then_frame_is_right_handed_and_reversed() {
        let mut r = Rng::new(0xf4a3_e003);
        let flip = Affine::from_axes(Vec3::X, Vec3::Y, -Vec3::Z, Point3::ORIGIN);
        for _ in 0..2_000 {
            let f = random_frame(&mut r);
            let Ok(m) = Affine::reflection(p(&mut r, 50.0), v(&mut r, 1.0)) else {
                continue;
            };
            let (g, sense) = f.transformed(&m).unwrap();
            assert_eq!(sense, Sense::Reversed);
            assert!(orthonormal(&g), "a stored frame is right-handed");
            assert!(near(*g.x(), m.apply_vec(*f.x()), 1e-14));
            assert!(near(*g.y(), m.apply_vec(*f.y()), 1e-14));
            assert!(near(*g.z(), -m.apply_vec(*f.z()), 1e-14));
            let (lhs, rhs) = (m * f.to_affine(), g.to_affine() * flip);
            for q in [Vec3::X, Vec3::Y, Vec3::Z, Vec3::new(3.0, -2.0, 5.0)] {
                assert!(near(lhs.apply_vec(q), rhs.apply_vec(q), 1e-13), "{q:?}");
            }
            assert!(near_p(
                lhs.apply(Point3::ORIGIN),
                rhs.apply(Point3::ORIGIN),
                1e-11
            ));
            // Mirroring back restores the frame and the sense.
            let (h, back) = g.transformed(&m).unwrap();
            assert_eq!(back, Sense::Reversed, "each mirror reverses once more");
            assert!(near(*h.x(), *f.x(), 1e-13) && near(*h.z(), *f.z(), 1e-13));
        }
    }

    #[test]
    fn a_positive_uniform_scale_keeps_the_directions_exact() {
        let mut r = Rng::new(0xecee_0019);
        for _ in 0..256 {
            let f = random_frame(&mut r);
            for k in [0.9875, 0.998, 1.002, 1.005, 3.0] {
                let a = Affine::uniform_scaling(Point3::new(1., 2., 3.), k).unwrap();
                let (g, sense) = f.transformed(&a).unwrap();
                assert_eq!(sense, Sense::Forward);
                assert_eq!(g.origin(), a.apply(f.origin()));
                assert_eq!((g.x(), g.z()), (f.x(), f.z()));
            }
        }
    }

    /// A frame read back from a record keeps axes a few roundings off unit, and their scaled
    /// images can be past what the square path takes: they are kept all the same. A matrix
    /// one rounding from a scale is not one, and goes the general way.
    #[test]
    fn a_scale_keeps_axes_read_a_few_roundings_off_unit() {
        let mut r = Rng::new(0xecee_0020);
        let (mut read, mut off_square) = (0, 0);
        for _ in 0..4096 {
            let f = random_frame(&mut r);
            let (x, z) = (f.x().as_vec(), f.z().as_vec());
            let Ok(f) = Frame::from_axes(f.origin(), x * (1.0 + 3.0 * f64::EPSILON), z) else {
                continue;
            };
            read += 1;
            let a = Affine::uniform_scaling(Point3::ORIGIN, 1.002).unwrap();
            let [ax, ay, az] = [f.x().as_vec(), f.y().as_vec(), f.z().as_vec()];
            let [ax, ay, az] = [ax, ay, az].map(|v| a.apply_vec(v));
            let square = f.square_image(a.apply(f.origin()), ax, ay, az, Sense::Forward);
            off_square += u32::from(square.is_none());
            let (g, _) = f.transformed(&a).unwrap();
            assert_eq!((g.x(), g.z()), (f.x(), f.z()));
        }
        assert!(read > 1000 && off_square > 0, "{read} {off_square}");

        let k = 1.002_f64;
        let near = Affine::from_axes(
            Vec3::X * k,
            Vec3::Y * k.next_up(),
            Vec3::Z * k,
            Point3::ORIGIN,
        );
        let f = random_frame(&mut r);
        let (g, _) = f.transformed(&near).unwrap();
        let general = Frame::new(
            near.apply(f.origin()),
            near.apply_vec(f.x().as_vec())
                .cross(near.apply_vec(f.y().as_vec())),
            near.apply_vec(f.x().as_vec()),
        );
        let ax = near.apply_vec(f.x().as_vec());
        let ay = near.apply_vec(f.y().as_vec());
        let az = near.apply_vec(f.z().as_vec());
        let square = f.square_image(near.apply(f.origin()), ax, ay, az, Sense::Forward);
        assert_eq!(Some(g), square.or(general));
    }

    /// Property (FU1): under a map whose matrix is exact (a power-of-two scale, a mirror in a
    /// coordinate plane, a quarter turn about a coordinate axis, through the origin) and its
    /// inverse, a frame on no world axis comes back to the bit, and each image is orthonormal.
    #[test]
    fn exact_maps_and_their_inverses_return_the_frame_to_the_bit() {
        let mut r = Rng::new(0xf4a3_e008);
        let o = Point3::ORIGIN;
        let maps = [
            Affine::uniform_scaling(o, 4.0).unwrap(),
            Affine::uniform_scaling(o, 0.125).unwrap(),
            Affine::reflection(o, Vec3::Y).unwrap(),
            Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, o),
            Affine::from_axes(Vec3::X, -Vec3::Z, Vec3::Y, o),
            Affine::uniform_scaling(o, 2.0).unwrap() * Affine::reflection(o, Vec3::X).unwrap(),
        ];
        for _ in 0..2_000 {
            let f = random_frame(&mut r);
            for a in &maps {
                let (g, sense) = f.transformed(a).unwrap();
                assert!(orthonormal(&g));
                let (h, back) = g.transformed(&a.inverse().unwrap()).unwrap();
                assert_eq!(h, f, "{a:?}");
                assert_eq!(back, sense);
            }
        }
    }

    /// A uniform scale keeps the axes; a non-uniform one keeps x's direction and the image
    /// plane of x and y; a map that flattens that plane gives no frame.
    #[test]
    fn scales_and_flattening() {
        let f = Frame::new(
            Point3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 1.0),
            Vec3::X,
        )
        .unwrap();
        let s = Affine::uniform_scaling(Point3::ORIGIN, 3.0).unwrap();
        let (g, sense) = f.transformed(&s).unwrap();
        assert_eq!(sense, Sense::Forward);
        assert!(near(*g.x(), *f.x(), TIGHT) && near(*g.z(), *f.z(), TIGHT));
        assert_eq!(g.origin(), Point3::new(3.0, 0.0, 0.0));
        let squash = Affine::from_axes(Vec3::X, Vec3::Y * 2.0, Vec3::Z * 0.5, Point3::ORIGIN);
        let (g, sense) = f.transformed(&squash).unwrap();
        assert_eq!(sense, Sense::Forward);
        assert!(orthonormal(&g));
        assert!(near(*g.x(), Vec3::X, TIGHT));
        let flat = Affine::from_axes(Vec3::X, Vec3::ZERO, Vec3::ZERO, Point3::ORIGIN);
        assert_eq!(f.transformed(&flat), None);
        let nan = Affine::translation(Vec3::new(f64::NAN, 0.0, 0.0));
        assert_eq!(f.transformed(&nan), None);
    }

    /// Scales at which the products of the images are too short for [`Frame::new`], are 0, or
    /// are infinite.
    const FAR_SCALES: [f64; 4] = [1e-7, 1e-9, 1e-200, 1e200];

    /// The map with the columns `x`, `y` and `z` times `k`.
    fn scaled_columns(x: Vec3, y: Vec3, z: Vec3, k: f64) -> Affine {
        Affine::from_axes(x * k, y * k, z * k, Point3::ORIGIN)
    }

    /// Property: a turn, or a turn and a mirror, gives the same axes and the same sense at each
    /// scale.
    #[test]
    fn the_scale_does_not_change_the_axes_or_the_sense() {
        let mut r = Rng::new(0xf4a3_e009);
        for _ in 0..500 {
            let f = random_frame(&mut r);
            // Two turns, so the columns are square only to a few roundings.
            let [m, n] = [0.7, 1.1]
                .map(|angle| Affine::rotation(Point3::ORIGIN, v(&mut r, 1.0), angle).unwrap());
            let turn = m * n * m * n;
            let (x, y, z) = (turn.x_axis(), turn.y_axis(), turn.z_axis());
            let (g, _) = f.transformed(&turn).unwrap();
            for k in FAR_SCALES {
                let (h, sense) = f.transformed(&scaled_columns(x, y, z, k)).unwrap();
                assert_eq!(sense, Sense::Forward, "{k:e}");
                assert!(orthonormal(&h));
                assert!(near(*h.x(), *g.x(), TIGHT) && near(*h.z(), *g.z(), TIGHT));

                let (h, sense) = f.transformed(&scaled_columns(-x, -y, -z, k)).unwrap();
                assert_eq!(sense, Sense::Reversed, "{k:e}");
                assert!(orthonormal(&h));
                assert!(near(*h.x(), -*g.x(), TIGHT) && near(*h.z(), *g.z(), TIGHT));
            }
        }
    }

    /// A shear keeps no axes square, so its frame is made again from the images.
    #[test]
    fn a_small_or_large_shear_has_a_frame() {
        for k in FAR_SCALES.into_iter().chain([9e-7, 1.0]) {
            for (z, expected) in [(Vec3::Z, Sense::Forward), (-Vec3::Z, Sense::Reversed)] {
                let a = scaled_columns(Vec3::X, Vec3::Y, Vec3::X + z, k);
                assert_eq!(Frame::WORLD.transformed(&a), Some((Frame::WORLD, expected)));
            }
        }
    }

    /// The square of the length of the image of y overflows here, and z is not square to it.
    #[test]
    fn a_very_long_image_of_y_keeps_z_the_normal() {
        for (k, long) in [(1e153, 2e154), (1e150, 1e155), (1e150, 1e153), (1.0, 1e5)] {
            for (sign, expected) in [(1.0, Sense::Forward), (-1.0, Sense::Reversed)] {
                let z = Vec3::new(0.0, 0.6 * k, sign * 0.8 * k);
                let a = Affine::from_axes(Vec3::X * k, Vec3::Y * long, z, Point3::ORIGIN);
                assert_eq!(Frame::WORLD.transformed(&a), Some((Frame::WORLD, expected)));
            }
        }
    }

    /// A map that keeps the axes square has its frame however far apart its stretches are,
    /// also where the square of the length of the image of y overflows.
    #[test]
    fn a_very_long_image_of_y_keeps_a_square_frame() {
        for (x, y) in [(1e-13, 1e155), (1.0, 1e200), (1e-140, 1e300)] {
            for (z, expected) in [(1.0, Sense::Forward), (-1.0, Sense::Reversed)] {
                let a = Affine::from_axes(Vec3::X * x, Vec3::Y * y, Vec3::Z * z, Point3::ORIGIN);
                assert_eq!(Frame::WORLD.transformed(&a), Some((Frame::WORLD, expected)));
            }
        }
    }

    /// An image past the largest number is not an image, though the other two axes have theirs.
    #[test]
    fn an_image_of_y_past_the_range_has_no_frame() {
        let half = core::f64::consts::FRAC_1_SQRT_2;
        // y is (h, h, 0), and the map takes it to (0, h 3e308, 0) or so.
        let x = Vec3::new(half, -half, 0.0);
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        let (big, unit) = (Vec3::Y * 1.5e308, Vec3::X);
        let a = Affine::from_axes(big + unit, big - unit, Vec3::Z, Point3::ORIGIN);
        assert!(!a.apply_vec(*f.y()).is_finite() && a.apply_vec(*f.x()).is_finite());
        assert_eq!(f.transformed(&a), None);
    }

    /// A singular map gives no frame at these scales, though the rounding of its images can
    /// leave a triple product that is not 0. Where the map takes x to 0, the rounded image of x
    /// is a short vector with any direction.
    #[test]
    fn a_small_or_large_singular_map_has_no_frame() {
        let mut r = Rng::new(0xf4a3_e00a);
        for _ in 0..500 {
            let f = random_frame(&mut r);
            let (x, y) = (v(&mut r, 1.0), v(&mut r, 1.0));
            for k in FAR_SCALES {
                for (y, z) in [
                    (y, x + y),
                    (y, Vec3::ZERO),
                    (x, x),
                    (Vec3::ZERO, Vec3::ZERO),
                ] {
                    assert_eq!(f.transformed(&scaled_columns(x, y, z, k)), None, "{k:e}");
                }
                let a = scaled_columns(x, y, x + y, k);
                let null = Vec3::new(1.0, 1.0, -1.0);
                let along = Frame::new(Point3::ORIGIN, null.cross(v(&mut r, 1.0)), null).unwrap();
                assert_eq!(along.transformed(&a), None, "{k:e}");
            }
        }
    }

    #[test]
    fn half_turns_negate_two_axes_exactly() {
        let mut r = Rng::new(0xf4a3_e007);
        for _ in 0..200 {
            let f = Frame::new(p(&mut r, 10.0), v(&mut r, 1.0), v(&mut r, 1.0)).unwrap();
            let h = f.half_turn_about_x();
            assert_eq!((h.origin(), h.x(), h.z()), (f.origin(), f.x(), -f.z()));
            assert_eq!(h.y(), -f.y());
            let h = f.half_turn_about_y();
            assert_eq!((h.origin(), h.x(), h.z()), (f.origin(), -f.x(), -f.z()));
            assert_eq!(h.y(), f.y());
        }
    }

    #[test]
    fn sense_signs() {
        assert_eq!(Sense::default(), Sense::Forward);
        assert_eq!(Sense::Forward.sign(), 1.0);
        assert_eq!(Sense::Reversed.sign(), -1.0);
        assert_eq!(Sense::Forward.reversed(), Sense::Reversed);
    }

    /// Property: every frame `new` and `transformed` build comes back from its own axes to
    /// the bit, which `new` does not give (it rounds the axes again).
    #[test]
    fn from_axes_gives_built_frames_back_to_the_bit() {
        let mut r = Rng::new(0xf4a3_e008);
        let mut renormalized = 0;
        for i in 0..20_000 {
            let s = [1e-6, 1e-3, 1.0, 1e3, 1e6][i % 5];
            let f = Frame::new(p(&mut r, 100.0), v(&mut r, s), v(&mut r, s));
            let Some(mut f) = f else { continue };
            // Random maps take `transformed`'s normalizing path; similarities (a rotation
            // and a scale) its exact path, which keeps axes within the same tolerance.
            let a = match i % 4 {
                1 => Some(Affine::from_axes(
                    v(&mut r, 1.0),
                    v(&mut r, 1.0),
                    v(&mut r, 1.0),
                    f.origin(),
                )),
                3 => Affine::rotation(f.origin(), v(&mut r, 1.0), 0.7)
                    .ok()
                    .and_then(|rot| Some(Affine::uniform_scaling(f.origin(), 3.0).ok()? * rot)),
                _ => None,
            };
            if let Some((g, _)) = a.and_then(|a| f.transformed(&a)) {
                f = g;
            }
            assert_eq!(Frame::from_axes(f.origin(), *f.x(), *f.z()), Ok(f));
            renormalized += usize::from(Frame::new(f.origin(), *f.z(), *f.x()) != Some(f));
            let x2 = Vec2::new(f.x().x, f.x().y);
            if let Some(g) = Frame2::new(Point2::new(f.origin().x, 1.0), x2) {
                assert_eq!(Frame2::from_axis(g.origin(), *g.x()), Ok(g));
            }
        }
        assert!(
            renormalized > 0,
            "new kept every frame: from_axes is not needed"
        );
    }

    #[test]
    fn from_axes_refuses_axes_off_by_more_than_rounding() {
        let o = Point3::ORIGIN;
        let tol = AXIS_TOLERANCE;
        assert_eq!(Frame::from_axes(o, Vec3::X, Vec3::Z), Ok(Frame::WORLD));
        let long = Vec3::X * (1.0 + 2.0 * tol);
        assert!(matches!(
            Frame::from_axes(o, long, Vec3::Z),
            Err(FrameError::NotUnit {
                axis: FrameAxis::X,
                ..
            })
        ));
        assert!(matches!(
            Frame::from_axes(o, Vec3::X, Vec3::Z * 0.5),
            Err(FrameError::NotUnit { axis: FrameAxis::Z, length_squared }) if length_squared == 0.25
        ));
        let tilted = Vec3::new(0.0, 1e-3, 1.0);
        let tilted = tilted / tilted.length();
        assert!(matches!(
            Frame::from_axes(o, Vec3::X + Vec3::Z * 1e-3, Vec3::Z),
            Err(FrameError::NotUnit { .. })
        ));
        assert!(matches!(
            Frame::from_axes(o, *Frame::WORLD.y(), tilted),
            Err(FrameError::NotSquare { .. })
        ));
        assert_eq!(
            Frame::from_axes(Point3::new(f64::NAN, 0.0, 0.0), Vec3::X, Vec3::Z),
            Err(FrameError::NotFinite)
        );
        assert_eq!(
            Frame::from_axes(o, Vec3::X, Vec3::new(0.0, 0.0, f64::INFINITY)),
            Err(FrameError::NotFinite)
        );
        let e = Frame::from_axes(o, Vec3::X, Vec3::X).unwrap_err();
        assert_eq!(
            (e.kind(), e.name()),
            (ErrorKind::Refused, "frame_not_square")
        );
        assert_eq!(
            Frame2::from_axis(Point2::ORIGIN, Vec2::new(0.0, 2.0)).map_err(|e| e.name()),
            Err("frame_not_unit")
        );
        assert_eq!(
            Frame2::from_axis(Point2::ORIGIN, Vec2::new(0.0, 1.0)).map(|f| *f.x()),
            Ok(Vec2::new(0.0, 1.0))
        );
    }

    /// The pin's `frame_axes_take_v_square_to_d_and_cross_them` (#22066): y keeps the part of
    /// the hint square to z, `x = y × z`; a hint along z or a z of no length is refused.
    #[test]
    fn toward_y_takes_the_hint_square_to_z_and_crosses_them() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let axes = |z: Vec3, h: Vec3| Frame::toward_y(o, z, h).map(|f| (*f.x(), *f.y()));
        assert_eq!(
            axes(Vec3::new(0.0, 0.0, 2.0), Vec3::new(0.0, 3.0, 5.0)),
            Some((Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)))
        );
        assert_eq!(
            axes(Vec3::new(0.0, 0.0, -1.0), Vec3::new(0.0, 1.0, 0.0)),
            Some((Vec3::new(-1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)))
        );
        assert!(axes(Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, 3.0)).is_none());
        assert!(axes(Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).is_none());
    }

    /// The pin's `frame_axes_are_a_frame_for_any_v_taken_and_refuse_one_along_d`: a hint
    /// along z or against it is refused; one leaned off z by 65 ulps or more along a unit
    /// square to it (past [`FRAME_LEAN`]) gives axes unit and square to z and each other
    /// within 8 ulps, y following the hint; so too at lengths of 1e300 and 1e-300.
    #[test]
    fn toward_y_is_a_frame_for_any_hint_taken_and_refuses_one_along_z() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let check = |z: Vec3, u: Vec3, h: Vec3| {
            let f = Frame::toward_y(o, z, h).unwrap();
            let (x, y) = (*f.x(), *f.y());
            for (a, b, want) in [
                (x, x, 1.0),
                (y, y, 1.0),
                (x, y, 0.0),
                (x, u, 0.0),
                (y, u, 0.0),
            ] {
                assert!((a.dot(b) - want).abs() < TIGHT, "{x:?} {y:?}");
            }
            assert!(y.dot(h) > 0.0);
        };
        // (2, 3, 6) / 7 and (6, 2, -3) / 7: unit and square to each other
        let d = Vec3::new(2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0);
        let q = Vec3::new(6.0 / 7.0, 2.0 / 7.0, -3.0 / 7.0);
        let leaned = |k: f64| d + q * (k * f64::EPSILON);
        assert!(Frame::toward_y(o, d, d).is_none());
        assert!(Frame::toward_y(o, d, d * -2.0).is_none());
        for k in [65.0, 100.0, 1e3, 1e4, 5e-7 / f64::EPSILON, 1e11, 1e15] {
            check(d, d, leaned(k));
        }
        check(d * 1e300, d, Vec3::new(1e300, 0.0, 0.0));
        check(d * 1e-300, d, Vec3::new(0.0, 0.0, 1e-300));
    }

    #[test]
    fn toward_first_takes_the_first_hint_off_the_axis_as_new_would() {
        let o = Point3::new(1.0, 2.0, 3.0);
        let hints = [Vec3::X, Vec3::Y, Vec3::Z];
        // The first hint off the axis is taken, and the frame is `new`'s for it, bit for bit.
        assert_eq!(
            Frame::toward_first(o, Vec3::Z, &hints),
            Frame::new(o, Vec3::Z, Vec3::X)
        );
        let tilted = Vec3::X * -2.0;
        assert_eq!(
            Frame::toward_first(o, tilted, &hints),
            Frame::new(o, tilted, Vec3::Y)
        );
        assert_eq!(
            Frame::toward_first(o, Vec3::Y * -3.0, &[Vec3::Y, Vec3::Y, Vec3::Z]),
            Frame::new(o, Vec3::Y * -3.0, Vec3::Z)
        );
        // An axis along every hint, no axis, no hints or an origin not finite: no frame.
        assert_eq!(
            Frame::toward_first(o, Vec3::X, &[Vec3::X, Vec3::X * -1.0]),
            None
        );
        assert_eq!(Frame::toward_first(o, Vec3::ZERO, &hints), None);
        assert_eq!(Frame::toward_first(o, Vec3::Z, &[]), None);
        assert_eq!(
            Frame::toward_first(Point3::new(f64::NAN, 0.0, 0.0), Vec3::Z, &hints),
            None
        );
    }
}
