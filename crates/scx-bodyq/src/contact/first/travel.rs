// Written for solidcorex. Apache-2.0.
//! A rigid motion from one place to another ([`Travel`]), and where it takes a part of a body over
//! a span of the way ([`Pose`]).
//!
//! A [`Brep`](scx_brep::Brep) holds no placement, and the search does not make one: a range of the
//! moved body along a direction is the body's own range along the direction turned back, plus a
//! shift. So the body is read where it lies, and only directions and boxes are carried over.

use core::f64::consts::TAU;

use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use super::super::ROUND;
use crate::error::{BodyqError, BodyqRefusal};

/// The most a travel may turn, in whole turns. More of them than any screw is driven by, and few
/// enough that an angle keeps its rounding far below a part's size.
const MOST_TURNS: f64 = 1024.0;

/// The farthest a travel may go, and the farthest from the origin its axis may stand, mm.
const FARTHEST: f64 = 1e9;

/// A motion of a rigid body: a shift along a direction, a turn about an axis, or both together at
/// an even rate, a screw.
///
/// The place on the way is a number from 0, where the body lies, to 1, the end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Travel {
    about: Point3,
    axis: UnitVec3,
    angle: f64,
    along: f64,
}

impl Travel {
    /// A shift by `length` along `direction`, against it for a negative one.
    ///
    /// # Errors
    ///
    /// [`BodyqRefusal::NotFinite`] for a number that is not finite, [`BodyqRefusal::NoDirection`]
    /// for a direction of no length, and [`BodyqRefusal::OutOfRange`] for a length past 1e9 mm.
    pub fn shift(direction: Vec3, length: Length) -> Result<Self, BodyqError> {
        Self::screw(Point3::ORIGIN, direction, 0.0, length)
    }

    /// A turn by `angle` radians, counter-clockwise about the line through `about` along `axis`.
    ///
    /// # Errors
    ///
    /// As [`Travel::screw`].
    pub fn turn(about: Point3, axis: Vec3, angle: f64) -> Result<Self, BodyqError> {
        Self::screw(about, axis, angle, Length::from_mm(0.0))
    }

    /// A turn by `angle` radians about the line through `about` along `axis` and at the same time a
    /// shift by `length` along it.
    ///
    /// # Errors
    ///
    /// [`BodyqRefusal::NotFinite`] for a number that is not finite, [`BodyqRefusal::NoDirection`]
    /// for an axis of no length, and [`BodyqRefusal::OutOfRange`] for more than 1024 turns, a
    /// length past 1e9 mm or an axis that stands farther out than that.
    pub fn screw(
        about: Point3,
        axis: Vec3,
        angle: f64,
        length: Length,
    ) -> Result<Self, BodyqError> {
        let along = length.mm();
        if !(about.is_finite() && axis.is_finite() && angle.is_finite() && along.is_finite()) {
            return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
        }
        let axis = axis
            .normalized()
            .ok_or(BodyqError::Refused(BodyqRefusal::NoDirection))?;
        if angle.abs() > MOST_TURNS * TAU
            || along.abs() > FARTHEST
            || about.max_dimension() > FARTHEST
        {
            return Err(BodyqError::Refused(BodyqRefusal::OutOfRange));
        }
        Ok(Self {
            about,
            axis,
            angle,
            along,
        })
    }

    /// The motion whose whole way is `share` of this one's: half of it for 0.5, and for a negative
    /// share the way back. A body moved to the place `s` runs back to where it lay by
    /// `scaled(-s)`, since a turn and a shift along its axis take the same places in either order.
    ///
    /// # Errors
    ///
    /// As [`Travel::screw`].
    pub fn scaled(&self, share: f64) -> Result<Self, BodyqError> {
        let along = Length::from_mm(self.along * share);
        let axis = self.axis.as_vec();
        Self::screw(self.about, axis, self.angle * share, along).map(|t| Self {
            axis: self.axis,
            ..t
        })
    }

    /// The same way from the end to the start, as the first body moves for the second to see it.
    pub(super) fn reversed(&self) -> Self {
        Self {
            angle: -self.angle,
            along: -self.along,
            ..*self
        }
    }

    /// The map that takes the body from where it lies to the place `s` on the way.
    #[must_use]
    pub fn at(&self, s: f64) -> Affine {
        let k = self.axis.as_vec();
        let shift = k * (self.along * s);
        let angle = self.angle * s;
        if angle == 0.0 {
            return Affine::translation(shift);
        }
        let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z].map(|e| turned(e, k, angle));
        let o = self.about.to_vec();
        let kept = o - (x * o.x + y * o.y + z * o.z);
        Affine::from_axes(x, y, z, (kept + shift).to_point())
    }

    /// The length of the path of a point `arm` from the axis over the whole way.
    pub(super) fn path(&self, arm: f64) -> f64 {
        fmath::hypot(self.angle * arm, self.along)
    }

    /// The greatest distance from the axis of a point of the box, rounded up; 0 where nothing
    /// turns.
    pub(super) fn arm(&self, bx: &Extent3d) -> f64 {
        if self.angle == 0.0 {
            return 0.0;
        }
        let k = self.axis.as_vec();
        let far = bx
            .corners()
            .into_iter()
            .map(|p| (p - self.about).cross(k).length())
            .fold(0.0, f64::max);
        far + 4.0 * ROUND * (far + self.about.max_dimension() + bx.max_dimension())
    }
}

/// `v` turned by `angle` about the unit `k`.
fn turned(v: Vec3, k: Vec3, angle: f64) -> Vec3 {
    let (s, c) = (fmath::sin(angle), fmath::cos(angle));
    v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c))
}

/// Where a body is over a span of its way: its place at the middle of the span, and how its points
/// move from there.
#[derive(Debug, Clone, Copy)]
pub(super) struct Pose {
    /// The images of the axes, and of the origin.
    axes: [Vec3; 3],
    origin: Vec3,
    /// The turn and the shift per unit of the way, and a point of the axis.
    turn: Vec3,
    shift: Vec3,
    about: Point3,
    /// Half the span.
    half: f64,
    /// The largest of the numbers a moved point is summed from.
    size: f64,
}

/// The range of a moved part along a direction.
#[derive(Debug, Clone, Copy)]
pub(super) struct Sweep {
    /// At the middle of the span.
    pub(super) mid: Ivl,
    /// Over the whole span.
    pub(super) all: Ivl,
}

impl Pose {
    /// The places `middle - half` to `middle + half` of `way`, for a body whose coordinates are at
    /// most `size`.
    pub(super) fn new(way: &Travel, middle: f64, half: f64, size: f64) -> Self {
        let m = way.at(middle);
        let k = way.axis.as_vec();
        Self {
            axes: [m.x_axis(), m.y_axis(), m.z_axis()],
            origin: m.translation_part(),
            turn: k * way.angle,
            shift: k * way.along,
            about: way.about,
            half,
            size: (2.0 + way.angle.abs()) * (size + way.about.max_dimension()) + way.along.abs(),
        }
    }

    /// Whether the body only shifts, and lies along its own axes.
    pub(super) fn is_shift(&self) -> bool {
        self.turn == Vec3::ZERO
    }

    /// Where the body's direction `v` points at the middle of the span.
    pub(super) fn direction(&self, v: Vec3) -> Vec3 {
        let [x, y, z] = self.axes;
        x * v.x + y * v.y + z * v.z
    }

    /// The direction of the body that points along `n` at the middle of the span.
    pub(super) fn back(&self, n: Vec3) -> Vec3 {
        let [x, y, z] = self.axes;
        Vec3::new(x.dot(n), y.dot(n), z.dot(n))
    }

    /// Where the body's point `p` is at the middle of the span.
    pub(super) fn point(&self, p: Point3) -> Point3 {
        (self.direction(p.to_vec()) + self.origin).to_point()
    }

    /// The point of the body that is at `q` at the middle of the span.
    pub(super) fn point_back(&self, q: Point3) -> Point3 {
        self.back(q.to_vec() - self.origin).to_point()
    }

    /// The velocity, per unit of the way, of the point that is at `q`.
    pub(super) fn velocity(&self, q: Point3) -> Vec3 {
        self.turn.cross(q - self.about) + self.shift
    }

    /// The turn per unit of the way.
    pub(super) const fn turn(&self) -> Vec3 {
        self.turn
    }

    /// Half the span.
    pub(super) const fn half(&self) -> f64 {
        self.half
    }

    /// The rounding of a moved point, or of a range along a unit vector.
    pub(super) fn rounding(&self) -> f64 {
        4.0 * ROUND * self.size
    }

    /// The range along `n` of a part that lies `arm` from the axis at most, given its range along
    /// any direction of its own body.
    ///
    /// A point `q` of the part goes from its place at the middle by
    /// `sin(a) k x r + (1 - cos a) k x (k x r) + d v` over `d` of the way, with `r = q - about`,
    /// the turn `a = d w` about `k` and the shift `v`. Along `n` that is
    /// `d (r . (n x w k) + n . v)`, whose factor is a range of the part along another direction,
    /// but for at most `(a^2 / 2 + a^3 / 6) arm`. So a part that moves across `n` has the range it
    /// had, however far it goes.
    pub(super) fn sweep(
        &self,
        n: Vec3,
        arm: f64,
        range: impl Fn(Vec3) -> Option<Ivl>,
    ) -> Option<Sweep> {
        let shifted = |v: Vec3, by: f64| {
            let r = range(self.back(v))?;
            let pad = self.rounding() * v.length();
            Some(Ivl::new(r.lo + by - pad, r.hi + by + pad))
        };
        let mid = shifted(n, n.dot(self.origin))?;
        let v = n.dot(self.shift);
        let (rate, bend) = if self.is_shift() {
            let pad = ROUND * self.shift.length() * n.length();
            (Ivl::new(v - pad, v + pad), 0.0)
        } else {
            let m = n.cross(self.turn);
            let a = self.turn.length() * self.half;
            (
                shifted(m, m.dot(self.origin - self.about.to_vec()) + v)?,
                (a * a / 2.0 + a * a * a / 6.0) * arm * n.length() * (1.0 + 4.0 * ROUND),
            )
        };
        let h = self.half * (1.0 + ROUND);
        let all = Ivl::new(
            mid.lo + (rate.lo * h).min(-rate.hi * h).min(0.0) - bend,
            mid.hi + (rate.hi * h).max(-rate.lo * h).max(0.0) + bend,
        );
        (mid.is_finite() && all.is_finite()).then_some(Sweep { mid, all })
    }

    /// The box, along the axes the other body lies in, of what is in the box `bx` of the moved
    /// body: at the middle of the span and over all of it.
    pub(super) fn boxes(&self, bx: &Extent3d, arm: f64) -> Option<[Extent3d; 2]> {
        let along = |n: Vec3| self.sweep(n, arm, |v| Some(box_range(bx, v)));
        let [x, y, z] = [along(Vec3::X)?, along(Vec3::Y)?, along(Vec3::Z)?];
        let of = |x: Ivl, y: Ivl, z: Ivl| Extent3d::from_bounds(x.lo, y.lo, z.lo, x.hi, y.hi, z.hi);
        Some([of(x.mid, y.mid, z.mid)?, of(x.all, y.all, z.all)?])
    }

    /// The most the point that is at `q` at the middle moves over half the span.
    pub(super) fn far(&self, q: Point3) -> f64 {
        self.velocity(q).length() * self.half + self.bend(q)
    }

    /// The most a line of this body along the unit `d` moves away from where it is at the middle,
    /// near its point `q` there, over the span: nothing where the body slides along the line or
    /// turns about it.
    ///
    /// The point goes across the line by its velocity's share there, but for the bend of its path.
    /// What it goes along the line, at most [`Self::far`], another point of the line makes up for,
    /// whose way there leans by the turn of `d`. All of it is convex along the line, so over a
    /// stretch it is greatest at an end.
    pub(super) fn slips(&self, q: Point3, d: Vec3) -> f64 {
        let v = self.velocity(q);
        let across = (v - d * v.dot(d)).length();
        let lean = d.cross(self.turn).length() * self.half;
        across * self.half + self.bend(q) + self.far(q) * lean + self.rounding()
    }

    /// The most the point `p` that stands still moves along the unit `d` over half the span, both
    /// as they are at the middle and `d` a direction of this body, seen from this body. It is
    /// convex in `p`, so over a box it is greatest at a corner.
    pub(super) fn runs(&self, p: Point3, d: Vec3) -> f64 {
        self.velocity(p).dot(d).abs() * self.half + self.bend(p) + self.rounding()
    }

    /// The most the path of the point at `q` leaves its tangent there over half the span.
    fn bend(&self, q: Point3) -> f64 {
        let w = self.turn.length();
        if w == 0.0 {
            return 0.0;
        }
        let a = w * self.half;
        let arm = (q - self.about).cross(self.turn).length() / w;
        (a * a / 2.0 + a * a * a / 6.0) * arm
    }
}

/// The range along `v` of the points of a box, rounded outward.
pub(super) fn box_range(bx: &Extent3d, v: Vec3) -> Ivl {
    let (lo, hi) = (bx.min(), bx.max());
    let (c, e) = (bx.mid(), (hi - lo) * 0.5);
    let at = v.dot(c.to_vec());
    let far = v.x.abs() * e.x + v.y.abs() * e.y + v.z.abs() * e.z;
    let pad =
        ROUND * (v.x.abs() + v.y.abs() + v.z.abs()) * bx.max_dimension().max(lo.max_dimension());
    Ivl::new(at - far - pad, at + far + pad)
}
