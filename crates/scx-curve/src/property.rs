// Written for solidcorex. Apache-2.0.
//! Where a property of a curve is zero, and where a measure of it is least or greatest: the
//! pin's curve property analysis (`Curve::global_property_analysis`, its solver
//! `CurvePropertyGs` and its function `CurvePropertyEfo`), as a certified search (research 88,
//! curve port slice 5).
//!
//! - **Properties.** A [`Property`] is a function `f(t)` of the curve's point and derivatives
//!   at `t`, written once over a scalar that carries `f`, `f'` and `f''/2` (a truncated series): over
//!   `f64` at a parameter, over [`Ivl`] for an enclosure over a range of parameters (from
//!   [`Curve::enclose_derivs_over`]). Each property is put in the units its tolerance is read
//!   in (a distance, the cosine of an angle, a curvature), where the pin zeroed products of
//!   raw derivatives; the zeros are the same where the curve's tangent is not zero.
//! - **Zeros** ([`Curve::property_zeros`]). The range is cut at the curve's breaks (knots,
//!   quarter turns: one enclosure each side of a break), and each piece is halved until a
//!   piece is (a) dropped, its enclosure of `f` not holding 0; (b) within the tolerance,
//!   its enclosure of `f` inside `[-tol, tol]`: a [`Zero::Along`] stretch (a curve lying in
//!   a plane, or touching one: a touch within the tolerance is the short stretch where it is
//!   within), checked first so that a span in a plane but for rounding, falling by a few
//!   ulps, is no crossing; (c) monotone, its enclosure of `f'` not holding 0: one zero where
//!   the ends' signs differ (proved, then halved to adjacent floats as [`Zero::At`]) and
//!   none where they agree; or (d) as narrow as two adjacent floats: a [`Zero::Near`], a zero of `f` not
//!   ruled out (a double zero, a touch, or a miss within rounding, where the tolerance is
//!   below the rounding). A property that never changes sign ([`Property::Along`],
//!   [`Property::Inflection`]) is searched the same way for the zeros of its slope where its
//!   value is within the tolerance: its least values.
//! - **Extremes** ([`Curve::least`], [`Curve::greatest`]). A [`Measure`] over the pieces,
//!   branch and bound: the incumbent is the least value met at a piece's ends; a piece whose
//!   enclosure is not below the incumbent less the gap is dropped, and so is a monotone one
//!   (its least value is at an end, which is met); the rest are halved, least bound first.
//!   An angle ([`Measure::Turn`]) jumps at its cut: a piece across it has no slope and is
//!   halved, never taken as monotone; a point on the view axis has no angle and is no answer.
//!
//! Against the pin: the pin looked for zeros from five Newton guesses on each Bézier span of
//! its cache tree (one guess for the angle and parallel properties) and kept what converged,
//! with culls by box for some properties; a zero between guesses that no guess reached was
//! missed, and a stretch on which the property is zero was found only when three guesses
//! landed on their own start. Here every zero is in an answer, and every answer holds one or
//! cannot rule one out. One unit of the [`Budget`] for each piece looked at, more for a
//! NURBS curve of high degree (`enclosure_units`, PF2125); the [`Stop`] is polled at the same
//! place.

use core::fmt;
use core::ops::{Add, Div, Mul, Neg, Sub};
use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::f64::consts::{PI, TAU};

use scx_algo::local_solve1d::{LocalSolve1d, Outcome};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQ};
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_num::wrap_angle;
use scx_nurbs::Approach;

use crate::Curve;
use crate::proximity::hull_breaks;
use scx_algo::geom::line::line_line_closest_point;

/// A property of a curve whose zeros [`Curve::property_zeros`] finds (the pin's
/// `CurvePropertyType`, the zero-finding kinds). `u` is the unit tangent, `C` the point,
/// `C'`, `C''`, `C'''` the derivatives, and `κ = |C' × C''| / |C'|³` the curvature.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Property {
    /// The tangent is square to the direction: `f = u · v`, the cosine of the angle
    /// (`PerpendicularToVector`; `MaximaToPlane` with its normal; `XNormal`, `YNormal`,
    /// `ZNormal` with the axes). Its zeros are the curve's extremes along `v`.
    Across(UnitVec3),
    /// The tangent is along the direction: `|u × v|` within the tolerance, the sine of the
    /// angle (`ParallelToVector`). Never negative: its least values are searched.
    Along(UnitVec3),
    /// The curve crosses the plane: `f = (C - origin) · normal`, a distance
    /// (`PlaneIntersection`; the pin's plane `abc · x + d = 0` is `normal = abc`, `origin = -d
    /// abc` for a unit `abc`).
    Plane {
        /// A point of the plane.
        origin: Point3,
        /// Its normal.
        normal: UnitVec3,
    },
    /// The curve crosses the cylinder: `f = |w| - radius`, a distance, `w` the part of `C -
    /// center` square to the axis (`CylinderIntersection`).
    Cylinder {
        /// A point of the axis.
        center: Point3,
        /// The axis.
        axis: UnitVec3,
        /// The radius.
        radius: f64,
    },
    /// The curve crosses the sphere: `f = |C - center| - radius`, a distance
    /// (`DistanceToPoint`).
    Sphere {
        /// The centre.
        center: Point3,
        /// The radius.
        radius: f64,
    },
    /// The point's distance from `p` is stationary: `f = u · (C - p)`, a distance
    /// (`PointInversion`): the nearest and farthest points, and every turn between.
    Foot(Point3),
    /// The distance from the line is stationary: `f = u · w`, a distance, `w` the part of
    /// `C - at` square to the line (`MaximaToLine`).
    LineFoot {
        /// A point of the line.
        at: Point3,
        /// Its direction.
        dir: UnitVec3,
    },
    /// The projected tangent passes through the projected point: `f = ((C - at) × u) ·
    /// normal`, a distance (`ProjectedTangentThroughPoint`).
    TangentThrough {
        /// The point.
        at: Point3,
        /// The direction of the projection.
        normal: UnitVec3,
    },
    /// A circle tangent to the line through `at` along `dir` at `at` is tangent to the
    /// curve: `f = (C - at) · (u + dir)`, a distance (the two tangent lengths equal; one of
    /// the two branches of `TangentToCircle`, [`Curve::tangent_circles`]).
    TangentCircle {
        /// The point of the line.
        at: Point3,
        /// Its direction.
        dir: UnitVec3,
    },
    /// The speed is `k`: `f = |C'| - k` (`FirstDerivativeLength`).
    Speed(f64),
    /// The speed stops changing: `f = u · C''`, the rate `d|C'|/dt` (a speed over a unit of
    /// parameter). Its zeros are where the speed is least or greatest (the solutions the pin's
    /// `MinimizeFirstDerivative` searched for by Newton; here certified, for
    /// [`check_cubic`](crate::cubic::check_cubic)'s test 12).
    SpeedRate,
    /// The radius of curvature is `r`: `f = r κ - 1` (`RadiusOfCurvature`), zero nowhere a
    /// stretch is straight.
    Radius(f64),
    /// The principal normal `n` is square to the view direction: `f = κ (n · v)`
    /// (`SilhouetteVector`). A curvature: zero along a straight stretch.
    SilhouetteView(UnitVec3),
    /// The principal normal is square to the line to the eye: `f = κ (n · (C - eye))`
    /// (`SilhouettePoint`). Dimensionless: zero along a straight stretch.
    SilhouetteEye(Point3),
    /// The curvature is zero: `κ` within the tolerance (`InflectionPoints`). Never negative:
    /// its least values are searched.
    Inflection,
}

/// What [`Curve::least`] and [`Curve::greatest`] measure (the pin's minimising and
/// maximising `CurvePropertyType`s).
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Measure {
    /// The speed `|C'|` (`MinimizeFirstDerivative`, `MaximizeFirstDerivative`).
    Speed,
    /// The curvature `κ`: its greatest is the least radius of curvature
    /// (`MinimizeRadiusOfCurvature`), its least the greatest radius
    /// (`MaximizeRadiusOfCurvature`).
    Curvature,
    /// The distance from the line through `at` along `normal`, the distance seen along it
    /// (`ProjectedPointMinimize`, `ProjectedPointMaximize`).
    ProjectedDistance {
        /// The point.
        at: Point3,
        /// The direction of the projection.
        normal: UnitVec3,
    },
    /// The sine of the angle between the plane square to `normal` and the direction from
    /// `origin` to the point, seen along `axis` (`MinimizeAngleToPlane`: the pin's measure
    /// is the angle, `asin` of this).
    AngleToPlane {
        /// The eye.
        origin: Point3,
        /// The direction of the view.
        axis: UnitVec3,
        /// The plane's normal.
        normal: UnitVec3,
    },
    /// The turn about `axis` from `from` to the direction from `origin` to the point (both
    /// seen along `axis`), in `(-pi, pi]` (`MinimizeDirectedAngle`), or counterclockwise in
    /// `[0, 2 pi)` when `ccw` (`MinimizeCcwAngle`). A point on the axis has no turn and is no
    /// answer.
    Turn {
        /// A point of the axis.
        origin: Point3,
        /// The axis.
        axis: UnitVec3,
        /// The direction the turn is taken from; its part along the axis is not read.
        from: UnitVec3,
        /// Counterclockwise in `[0, 2 pi)`, not in `(-pi, pi]`.
        ccw: bool,
    },
}

/// One answer of [`Curve::property_zeros`], in increasing parameter order.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Zero {
    /// A zero, proved: the property changes sign once between two adjacent floats, and this
    /// is one of them (for a property that never changes sign, its slope does, and the value
    /// there is within the tolerance).
    At(f64),
    /// A zero not ruled out: the narrowest range the search reaches (two adjacent floats)
    /// whose enclosure holds 0, where the slope's does too (a double zero, a touch, or a miss
    /// within rounding).
    Near(f64),
    /// A stretch over which the property is within the tolerance everywhere.
    Along(Extent1d),
}

impl Zero {
    /// The first parameter of the answer.
    #[must_use]
    pub const fn start(&self) -> f64 {
        match self {
            Self::At(t) | Self::Near(t) => *t,
            Self::Along(e) => e.min(),
        }
    }

    /// The last parameter of the answer.
    #[must_use]
    pub const fn end(&self) -> f64 {
        match self {
            Self::At(t) | Self::Near(t) => *t,
            Self::Along(e) => e.max(),
        }
    }
}

/// The least or greatest value of a [`Measure`] ([`Curve::least`], [`Curve::greatest`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Extreme {
    /// Where it was met.
    pub at: f64,
    /// The value there.
    pub value: f64,
}

/// Why a property search gave no answer.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum PropertyError {
    /// The range is not finite, not ordered, or (for a NURBS curve) not inside its domain.
    Range {
        /// The range asked.
        over: Extent1d,
    },
    /// The tolerance (or gap) is not a positive finite number, or a property's size is not
    /// finite.
    Tolerance {
        /// The value given.
        tol: f64,
    },
    /// The range crosses more breaks than a search takes.
    Breaks,
    /// Two directions that must span a plane are parallel
    /// ([`PointQuery::Directed`](crate::PointQuery::Directed)'s view and direction, or
    /// [`PointQuery::Pivot`](crate::PointQuery::Pivot)'s point offset from the pivot along
    /// the axis).
    Parallel,
    /// An answer seen from an eye may lie on the plane through the eye parallel to the
    /// picture, where the search cannot tell whether the two rays part (a meeting at
    /// infinity) or not ([`PairEquations::Sighted`](crate::PairEquations::Sighted)).
    Horizon,
    /// The curve stops (its speed is zero) at the end `at` of a piece, where the measure
    /// has no limit the search can take: a stop that is not an ordinary cusp for the greatest
    /// curvature, or any stop for the least (the pin's `ZeroTangent` from its radius of
    /// curvature measures).
    Stationary {
        /// Where the curve stops.
        at: f64,
    },
    /// The search ran out of its budget.
    Exhausted(Exhausted),
    /// The caller stopped the search.
    Stopped,
}

impl PropertyError {
    /// The error's kind: [`ErrorKind::Unsupported`] for a range past the breaks a search
    /// takes and an answer the search cannot place about the horizon (a method's limit, row
    /// `PF3739`); the other causes are the caller's.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Breaks | Self::Horizon => ErrorKind::Unsupported,
            Self::Range { .. }
            | Self::Tolerance { .. }
            | Self::Parallel
            | Self::Stationary { .. } => ErrorKind::Refused,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Range { .. } => "property_range",
            Self::Tolerance { .. } => "property_tolerance",
            Self::Breaks => "property_breaks",
            Self::Parallel => "property_parallel",
            Self::Horizon => "property_horizon",
            Self::Stationary { .. } => "property_stationary",
            Self::Exhausted(_) => "property_exhausted",
            Self::Stopped => "property_stopped",
        }
    }
}

impl From<Exhausted> for PropertyError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for PropertyError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

impl fmt::Display for PropertyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Range { over } => write!(
                f,
                "the range [{}, {}] is not a finite range of the curve",
                over.min(),
                over.max()
            ),
            Self::Tolerance { tol } => write!(f, "{tol} is not a positive finite tolerance"),
            Self::Breaks => write!(f, "the range crosses too many breaks of the curve"),
            Self::Parallel => write!(f, "the two directions are parallel: they span no plane"),
            Self::Horizon => write!(
                f,
                "a meeting seen from the eye may lie at infinity: the search cannot tell"
            ),
            Self::Stationary { at } => write!(
                f,
                "the curve stops at {at}, where the measure has no limit to search"
            ),
            Self::Exhausted(_) => write!(f, "the property search ran out of its budget"),
            Self::Stopped => write!(f, "the property search was stopped"),
        }
    }
}

impl std::error::Error for PropertyError {}

type Result<T> = core::result::Result<T, PropertyError>;

// ---- the scalar ------------------------------------------------------------------------------

/// The numbers a property is evaluated over: `f64` at a parameter, [`Ivl`] over a range.
trait Num:
    Copy
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    fn of(x: f64) -> Self;
    fn root(self) -> Self;
    /// The angle of `(x, y)`: in `(-pi, pi]`, or in `[0, 2 pi)` when `ccw`; with whether a
    /// range of points crosses the angle's cut (where it jumps), or holds the origin (where
    /// it has none). A point at the origin has no angle (NaN).
    fn turn(y: Self, x: Self, ccw: bool) -> (Self, bool);
}

impl Num for f64 {
    fn of(x: f64) -> Self {
        x
    }
    fn root(self) -> Self {
        scx_num::vector3d::sqrt(self)
    }
    fn turn(y: Self, x: Self, ccw: bool) -> (Self, bool) {
        if x == 0.0 && y == 0.0 {
            return (f64::NAN, false);
        }
        let a = <f64 as Trig>::atan2(y, x);
        let a = if ccw {
            if a < 0.0 { a + TAU } else { a }
        } else if y == 0.0 {
            wrap_angle(a)
        } else {
            // Only the cut itself is brought to pi. Just past it the angle may round to -pi, and
            // that stays: the enclosure of such a point has no pi in it.
            a
        };
        (a, false)
    }
}

impl Num for Ivl {
    fn of(x: f64) -> Self {
        Ivl::from(x)
    }
    fn root(self) -> Self {
        self.sqrt()
    }
    fn turn(y: Self, x: Self, ccw: bool) -> (Self, bool) {
        let (y0, x0) = (holds_zero(y), holds_zero(x));
        let half = Ivl::from(PI);
        if y0 && x0 {
            return (Ivl::whole(), true);
        }
        // The cut: the negative x axis for (-pi, pi], the positive one for [0, 2 pi).
        if y0 && ((!ccw && x.lo < 0.0) || (ccw && x.hi > 0.0)) {
            let top = if ccw { half + half } else { half };
            let low = if ccw { Ivl::from(0.0) } else { -half };
            return (Ivl::new(low.lo, top.hi), true);
        }
        if !ccw {
            return (<Ivl as Trig>::atan2(y, x), false);
        }
        if y0 {
            // about the negative x axis: pi plus the angle of (-x, -y), off its cut
            return (half + <Ivl as Trig>::atan2(-y, -x), false);
        }
        let a = <Ivl as Trig>::atan2(y, x);
        (if y.hi < 0.0 { a + (half + half) } else { a }, false)
    }
}

/// A function of `t` near a parameter (or over a range): its value `v`, slope `d` and half
/// its second derivative `h`, the series `v + d s + h s^2` truncated there.
#[derive(Clone, Copy, Debug)]
struct Tay<T> {
    v: T,
    d: T,
    h: T,
}

impl<T: Num> Add for Tay<T> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self {
            v: self.v + o.v,
            d: self.d + o.d,
            h: self.h + o.h,
        }
    }
}

impl<T: Num> Sub for Tay<T> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Self {
            v: self.v - o.v,
            d: self.d - o.d,
            h: self.h - o.h,
        }
    }
}

impl<T: Num> Neg for Tay<T> {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            v: -self.v,
            d: -self.d,
            h: -self.h,
        }
    }
}

impl<T: Num> Mul for Tay<T> {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Self {
            v: self.v * o.v,
            d: self.v * o.d + self.d * o.v,
            h: self.v * o.h + self.d * o.d + self.h * o.v,
        }
    }
}

impl<T: Num> Div for Tay<T> {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        let v = self.v / o.v;
        let d = (self.d - v * o.d) / o.v;
        let h = (self.h - v * o.h - d * o.d) / o.v;
        Self { v, d, h }
    }
}

impl<T: Num> Num for Tay<T> {
    fn of(x: f64) -> Self {
        Self {
            v: T::of(x),
            d: T::of(0.0),
            h: T::of(0.0),
        }
    }
    fn root(self) -> Self {
        let v = self.v.root();
        let two_v = v + v;
        let d = self.d / two_v;
        let h = (self.h - d * d) / two_v;
        Self { v, d, h }
    }
    fn turn(y: Self, x: Self, ccw: bool) -> (Self, bool) {
        let (v, jumped) = T::turn(y.v, x.v, ccw);
        if jumped {
            // no slope across a jump: a NaN holds every value
            let none = T::of(f64::NAN);
            return (
                Self {
                    v,
                    d: none,
                    h: none,
                },
                true,
            );
        }
        // θ' = c / r², c = x y' - y x'; θ'' = (c' r² - c (r²)') / r⁴, c' = x y'' - y x''.
        let two = T::of(2.0);
        let r2 = x.v * x.v + y.v * y.v;
        let c = x.v * y.d - y.v * x.d;
        let d = c / r2;
        let c1 = (x.v * y.h - y.v * x.h) * two;
        let r21 = (x.v * x.d + y.v * y.d) * two;
        let h = (c1 * r2 - c * r21) / (r2 * r2 * two);
        (Self { v, d, h }, false)
    }
}

/// The curve's point and first three derivatives as series: `c[k]` is `C^(k)`.
type Frame<T> = [Vec3<Tay<T>>; 4];

fn lift<T: Num>(v: Vec3) -> Vec3<Tay<T>> {
    Vec3::new(Tay::of(v.x), Tay::of(v.y), Tay::of(v.z))
}

fn len<T: Num>(v: Vec3<Tay<T>>) -> Tay<T> {
    v.dot(v).root()
}

/// `C^(k)`, `C^(k+1)` and `C^(k+2) / 2` from a jet of five derivatives, about `about`.
fn frame<T: Num>(point: Point3<T>, d: [Vec3<T>; 5], about: Point3) -> Frame<T> {
    let half = T::of(0.5);
    let p = Vec3::new(
        point.x - T::of(about.x),
        point.y - T::of(about.y),
        point.z - T::of(about.z),
    );
    let series = |a: Vec3<T>, b: Vec3<T>, c: Vec3<T>| {
        let one = |v: T, d: T, h: T| Tay { v, d, h: h * half };
        Vec3::new(one(a.x, b.x, c.x), one(a.y, b.y, c.y), one(a.z, b.z, c.z))
    };
    let [d1, d2, d3, d4, d5] = d;
    [
        series(p, d1, d2),
        series(d1, d2, d3),
        series(d2, d3, d4),
        series(d3, d4, d5),
    ]
}

/// The part of `w` square to the unit `a`.
fn square_to<T: Num>(w: Vec3<Tay<T>>, a: UnitVec3) -> Vec3<Tay<T>> {
    let a = lift::<T>(a.as_vec());
    let s = w.dot(a);
    w - a * s
}

impl Property {
    /// The point the property's frame is taken about, so that a distance carries the rounding
    /// of its own size, not of the coordinates'.
    fn about(&self) -> Point3 {
        match *self {
            Self::Plane { origin: p, .. }
            | Self::Cylinder { center: p, .. }
            | Self::Sphere { center: p, .. }
            | Self::Foot(p)
            | Self::LineFoot { at: p, .. }
            | Self::TangentThrough { at: p, .. }
            | Self::TangentCircle { at: p, .. }
            | Self::SilhouetteEye(p) => p,
            _ => Point3::new(0.0, 0.0, 0.0),
        }
    }

    /// Whether the property never changes sign (its least values are its zeros).
    const fn touches(&self) -> bool {
        matches!(self, Self::Along(_) | Self::Inflection)
    }

    /// The size the property's sizes must keep finite, checked before a search.
    fn sizes_finite(&self) -> bool {
        match *self {
            Self::Cylinder { radius, .. } | Self::Sphere { radius, .. } => radius.is_finite(),
            Self::Speed(k) => k.is_finite(),
            Self::Radius(r) => r.is_finite(),
            _ => true,
        }
    }

    /// `f` over the frame (taken about [`Property::about`]).
    fn value<T: Num>(&self, c: &Frame<T>) -> Tay<T> {
        let [p, d1, d2, _] = *c;
        let unit = || d1 / len(d1);
        // κ n |C'|⁴ = (C' × C'') × C', so κ n = that over |C'|⁴.
        let bent = || {
            let s = d1.dot(d1);
            (d1.cross(d2)).cross(d1) / (s * s)
        };
        match *self {
            Self::Across(v) => unit().dot(lift(v.as_vec())),
            Self::Along(v) => {
                let w = unit().cross(lift(v.as_vec()));
                w.dot(w)
            }
            Self::Plane { normal, .. } => p.dot(lift(normal.as_vec())),
            Self::Cylinder { axis, radius, .. } => len(square_to(p, axis)) - Tay::of(radius),
            Self::Sphere { radius, .. } => len(p) - Tay::of(radius),
            Self::Foot(_) => unit().dot(p),
            Self::LineFoot { dir, .. } => unit().dot(square_to(p, dir)),
            Self::TangentThrough { normal, .. } => p.cross(unit()).dot(lift(normal.as_vec())),
            Self::TangentCircle { dir, .. } => p.dot(unit() + lift(dir.as_vec())),
            Self::Speed(k) => len(d1) - Tay::of(k),
            Self::SpeedRate => unit().dot(d2),
            Self::Radius(r) => Tay::of(r) * curvature(d1, d2) - Tay::of(1.0),
            Self::SilhouetteView(v) => bent().dot(lift(v.as_vec())),
            Self::SilhouetteEye(_) => bent().dot(p),
            Self::Inflection => {
                let k = curvature(d1, d2);
                k * k
            }
        }
    }
}

/// `κ = |C' × C''| / |C'|³`.
fn curvature<T: Num>(d1: Vec3<Tay<T>>, d2: Vec3<Tay<T>>) -> Tay<T> {
    let s = len(d1);
    len(d1.cross(d2)) / (s * s * s)
}

impl Measure {
    fn about(&self) -> Point3 {
        match *self {
            Self::ProjectedDistance { at, .. } => at,
            Self::AngleToPlane { origin, .. } | Self::Turn { origin, .. } => origin,
            _ => Point3::new(0.0, 0.0, 0.0),
        }
    }

    fn value<T: Num>(&self, c: &Frame<T>) -> Tay<T> {
        let [p, d1, d2, _] = *c;
        match *self {
            Self::Speed => len(d1),
            Self::Curvature => curvature(d1, d2),
            Self::ProjectedDistance { normal, .. } => len(square_to(p, normal)),
            Self::AngleToPlane { axis, normal, .. } => {
                let w = square_to(p, axis);
                let s = w.dot(lift(normal.as_vec())) / len(w);
                (s * s).root()
            }
            Self::Turn {
                axis, from, ccw, ..
            } => {
                let w = square_to(p, axis);
                let (x, y) = turn_axes(axis, from);
                Tay::turn(w.dot(lift(y)), w.dot(lift(x)), ccw).0
            }
        }
    }

    /// Whether the measure is defined at `axis` and `from` (a turn needs a `from` off the
    /// axis).
    fn defined(&self) -> bool {
        match *self {
            Self::Turn { axis, from, .. } => {
                let (x, _) = turn_axes(axis, from);
                x.length_squared() > 0.0 && x.is_finite()
            }
            _ => true,
        }
    }
}

/// The unit `x` (`from` square to the axis) and `y = axis × x` a turn is measured in; `x`
/// zero when `from` is along the axis.
fn turn_axes(axis: UnitVec3, from: UnitVec3) -> (Vec3, Vec3) {
    let a = axis.as_vec();
    let f = from.as_vec();
    let x = f - a * f.dot(a);
    let x = x
        .normalized()
        .map_or(Vec3::new(0.0, 0.0, 0.0), UnitVec3::as_vec);
    (x, a.cross(x))
}

// ---- evaluation ------------------------------------------------------------------------------

/// The frame at `t` (as `f64`), the side `side` of a break.
fn frame_at(curve: &Curve, t: f64, side: Approach, about: Point3) -> Frame<f64> {
    let j = curve.jet_over::<f64, 5>(t, side);
    frame(j.point, j.d, about)
}

/// The frame enclosed at `t` (a point, rounding counted), the side `side` of a break.
fn frame_ivl_at(curve: &Curve, t: f64, side: Approach, about: Point3) -> Frame<Ivl> {
    let j = curve.jet_over::<Ivl, 5>(Ivl::from(t), side);
    frame(j.point, j.d, about)
}

/// The frame enclosed over `[a, b]`, inside one piece.
fn frame_over(curve: &Curve, a: f64, b: f64, about: Point3) -> Frame<Ivl> {
    // centred: the search halves pieces down to the floats (PF2407)
    let j = curve.enclose_derivs_centred::<5>(Ivl::new(a, b));
    frame(j.point, j.d, about)
}

fn holds_zero(x: Ivl) -> bool {
    // A NaN end holds everything.
    !(x.lo > 0.0 || x.hi < 0.0)
}

fn sign(x: Ivl) -> Option<bool> {
    if x.lo > 0.0 {
        Some(true)
    } else if x.hi < 0.0 {
        Some(false)
    } else {
        None
    }
}

/// The pieces of `over`: the curve's breaks inside it, refusing a range that is not the
/// curve's.
pub(crate) fn pieces(curve: &Curve, over: Extent1d) -> Result<Vec<f64>> {
    let (a, b) = (over.min(), over.max());
    let bad = PropertyError::Range { over };
    if !(a.is_finite() && b.is_finite() && a < b) {
        return Err(bad);
    }
    if let Curve::Nurbs(n) = curve {
        let d = n.domain();
        if a < d.min() || b > d.max() {
            return Err(bad);
        }
    }
    hull_breaks(curve, a, b).ok_or(PropertyError::Breaks)
}

pub(crate) fn charge(budget: &mut Budget, stop: &Stop) -> Result<()> {
    budget.charge(1).map_err(PropertyError::Exhausted)?;
    stop.check().map_err(|_| PropertyError::Stopped)
}

/// The units one piece enclosure of `curve` costs in the property searches
/// ([`Curve::property_zeros`], [`Curve::least`], [`Curve::greatest`] and the shape check's
/// speed pieces): `ceil((p + 1)^2 / 16)` for a NURBS curve of degree `p` (1 up to degree 3, 3
/// at 5, 7 at 9), 1 for any other kind. An enclosure's work grows about as the square of the
/// order (measured: 20, 41 and 104 us a piece at degrees 3, 5 and 9 for a rational curve), so
/// a unit costs about the same at every degree and the budget bounds the search's time
/// (PF2125: a degree-9 edge's radius search took 56 us a unit, about 940 s under 2^24; the
/// measured figures are in [`Budget`]'s doc).
#[must_use]
pub fn enclosure_units(curve: &Curve) -> u64 {
    match curve {
        Curve::Nurbs(n) => {
            let order = n.degree() as u64 + 1;
            (order * order).div_ceil(16).max(1)
        }
        _ => 1,
    }
}

/// [`charge`] of `units` units.
pub(crate) fn charge_units(budget: &mut Budget, stop: &Stop, units: u64) -> Result<()> {
    budget.charge(units).map_err(PropertyError::Exhausted)?;
    stop.check().map_err(|_| PropertyError::Stopped)
}

pub(crate) fn tolerance(tol: f64) -> Result<f64> {
    if tol.is_finite() && tol > 0.0 {
        Ok(tol)
    } else {
        Err(PropertyError::Tolerance { tol })
    }
}

/// `[a, b]`: the ends here are parameters of a finite range, so always finite.
fn extent(a: f64, b: f64) -> Option<Extent1d> {
    Extent1d::spanning(a, b)
}

/// The function a zero search halves: `F` (the property, or its slope for one that never
/// changes sign) with its slope, and the value a touch must keep within the tolerance.
struct Search<'a> {
    curve: &'a Curve,
    prop: Property,
    about: Point3,
    tol: f64,
}

/// `F`, `F'` and the touch value (`None` for a property that changes sign); `half_bend`
/// encloses `F'' / 2` for a property that changes sign (the whole line for a touch, whose
/// `F` is already a slope).
struct Encl {
    f: Ivl,
    slope: Ivl,
    half_bend: Ivl,
    touch: Option<Ivl>,
}

impl Search<'_> {
    fn encl(&self, c: &Frame<Ivl>) -> Encl {
        let v = self.prop.value(c);
        if self.prop.touches() {
            Encl {
                f: v.d,
                slope: v.h + v.h,
                half_bend: Ivl::whole(),
                touch: Some(v.v),
            }
        } else {
            Encl {
                f: v.v,
                slope: v.d,
                half_bend: v.h,
                touch: None,
            }
        }
    }

    fn over(&self, a: f64, b: f64) -> Encl {
        self.encl(&frame_over(self.curve, a, b, self.about))
    }

    /// `F` enclosed at `t`, from inside the piece `[a, b]`.
    fn at_ivl(&self, t: f64, a: f64, b: f64) -> Encl {
        let side = if t >= b && t > a {
            Approach::Below
        } else {
            Approach::Above
        };
        self.encl(&frame_ivl_at(self.curve, t, side, self.about))
    }

    /// `F` at `t` from inside `[a, b]`, as a float.
    fn at(&self, t: f64, a: f64, b: f64) -> f64 {
        let side = if t >= b && t > a {
            Approach::Below
        } else {
            Approach::Above
        };
        let v = self.prop.value(&frame_at(self.curve, t, side, self.about));
        if self.prop.touches() { v.d } else { v.v }
    }

    /// Whether a touch value may be within the tolerance squared (the never-negative
    /// properties are squares, [`Property::value`]).
    fn touch_within(&self, touch: Option<Ivl>) -> bool {
        touch.is_none_or(|g| g.lo <= self.tol * self.tol || g.lo.is_nan())
    }

    /// `F` and its slope at `t` from inside `[a, b]`, as floats.
    fn at_slope(&self, t: f64, a: f64, b: f64) -> (f64, f64) {
        let side = if t >= b && t > a {
            Approach::Below
        } else {
            Approach::Above
        };
        let v = self.prop.value(&frame_at(self.curve, t, side, self.about));
        if self.prop.touches() {
            (v.d, v.h + v.h)
        } else {
            (v.v, v.d)
        }
    }

    /// [`Curve::property_zeros_sampled`] on the piece `[a, b]`, into `out`; answers `F` read
    /// from inside the piece at `a` and at `b` (`None` for an empty piece).
    fn sampled_piece(&self, a: f64, b: f64, out: &mut Vec<f64>) -> Option<[f64; 2]> {
        let at = |s: f64| a + (b - a) * s;
        // the pin's guesses, in its order (`ivl.evaluate(0.5, 0, 1, 0.25, 0.75)`)
        let guesses = [at(0.5), a, b, at(0.25), at(0.75)];
        let piece = Extent1d::new(a, b)?;
        let solve = LocalSolve1d {
            domain: ParamDomain::Bounded(piece),
            desired_accuracy: EFF_ZERO_SQ,
            acceptable_accuracy: self.tol,
            ..LocalSolve1d::new()
        };
        // a sign change between neighbouring guesses: its crossing, halved to the floats
        let mut sorted = guesses.map(|t| (t, self.at(t, a, b)));
        sorted.sort_by(|x, y| x.0.total_cmp(&y.0));
        // `F` read from inside the piece at its two ends (the guesses at `a` and `b`)
        let ends = [sorted[0].1, sorted[4].1];
        let mut bracketed: Vec<[f64; 2]> = Vec::new();
        for w in sorted.windows(2) {
            let &[(lo, flo), (hi, fhi)] = w else {
                continue;
            };
            if lo < hi && flo != 0.0 && fhi != 0.0 && (flo > 0.0) != (fhi > 0.0) {
                out.push(self.crossing(lo, hi, a, b, flo > 0.0));
                bracketed.push([lo, hi]);
            }
        }
        let mut serendipities = 0;
        let mut found = Vec::new();
        for (k, &guess) in guesses.iter().enumerate() {
            let root = match solve.solve(
                |t| Ok::<_, core::convert::Infallible>(self.at_slope(t, a, b)),
                guess,
            ) {
                Ok(Outcome::Root(t)) if (a..=b).contains(&t) => Some(t),
                _ => None,
            };
            let Some(t) = root else {
                // the pin: no answer from the middle guess, none in the piece
                if k == 0 {
                    break;
                }
                continue;
            };
            // (a short piece's guesses are nearer than that to one another)
            if (t - guess).abs() <= EFF_ZERO * (b - a).min(1.0) {
                serendipities += 1;
            }
            found.push(t);
        }
        // the pin's Range solution: three guesses on zeros, the piece within the tolerance
        if serendipities >= 3 {
            out.extend([a, b]);
            return Some(ends);
        }
        out.extend(
            found
                .into_iter()
                .filter(|t| !bracketed.iter().any(|[lo, hi]| lo <= t && t <= hi)),
        );
        Some(ends)
    }

    /// The one sign change of `F` in `[lo, hi]` (`F(lo)` of sign `up`'s opposite), halved to
    /// adjacent floats; the float whose value is nearer zero.
    fn crossing(&self, mut lo: f64, mut hi: f64, a: f64, b: f64, low_positive: bool) -> f64 {
        loop {
            let mid = 0.5 * lo + 0.5 * hi;
            if !(lo < mid && mid < hi) {
                break;
            }
            let f = self.at(mid, a, b);
            if f == 0.0 {
                return mid;
            }
            if (f > 0.0) == low_positive {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        if self.at(lo, a, b).abs() <= self.at(hi, a, b).abs() {
            lo
        } else {
            hi
        }
    }
}

impl Curve {
    /// Every place over `over` where `prop` is zero, to `tol` in the property's own unit
    /// ([`Property`]): the pin's `GlobalPropertyAnalysis` for its zero-finding properties (module
    /// docs). In increasing order; stretches within `tol` joined.
    ///
    /// # Errors
    ///
    /// [`PropertyError::Range`] for a range that is not finite, not ordered or (a NURBS
    /// curve) outside its domain; [`PropertyError::Tolerance`] for a tolerance or a size that
    /// is not positive and finite; [`PropertyError::Breaks`] for a range across too many
    /// breaks; [`PropertyError::Exhausted`] and [`PropertyError::Stopped`] from the budget and
    /// the stop.
    pub fn property_zeros(
        &self,
        over: Extent1d,
        prop: Property,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Zero>> {
        self.zeros_in(over, prop, tol, Seek::Zeros, budget, stop)
    }

    /// A place where the curve may stop within `over`, or `None` where its speed is proved off
    /// zero over the whole range.
    ///
    /// `None` is the claim: no stop. `Some` is only a candidate, the middle of the first piece
    /// left with every component of `C'` enclosed about zero that is not halved further: one the
    /// curve runs at most `moves` over, or one with no parameter between its ends in `f64`,
    /// however far the curve runs over it. Neither shows a stop: the components need not be zero
    /// together, and such a piece may hold any length. A caller may choose a route by it, not
    /// place anything.
    ///
    /// Row `PF7462`: the unit tangent and the curvature `|C' x C''| / |C'|^3` are `0 / 0` at a
    /// stop. Next to one, at `d` from it, the numerator's terms cancel to the third power of
    /// `d`, so an enclosure of the curvature says something only over pieces about `d^2` wide:
    /// [`Curve::property_zeros`] of [`Property::Radius`] halves some `1 / d` of them for each
    /// `d`, down to the floats (a quartic run on past its end over its stop: its whole budget,
    /// over 13 minutes). This search reads the speed alone, whose enclosure narrows with the
    /// piece, and so ends within a few dozen halvings: asked first, it says where that one
    /// may have no answer to look for.
    ///
    /// # Errors
    ///
    /// Those of [`Curve::property_zeros`], with `moves` as the tolerance.
    pub fn stop_within(
        &self,
        over: Extent1d,
        moves: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>> {
        let moves = tolerance(moves)?;
        let units = enclosure_units(self);
        for w in pieces(self, over)?.windows(2) {
            let [a, b] = *w else { continue };
            // Right halves wait under left ones: the first stop is met first.
            let mut stack = vec![(a, b)];
            while let Some((lo, hi)) = stack.pop() {
                charge_units(budget, stop, units)?;
                let [d] = self.enclose_derivs_centred::<1>(Ivl::new(lo, hi)).d;
                if ![d.x, d.y, d.z].into_iter().all(holds_zero) {
                    continue;
                }
                let mid = 0.5 * lo + 0.5 * hi;
                let runs = d.dot(d).hi.sqrt() * (hi - lo);
                if runs <= moves || !(lo < mid && mid < hi) {
                    return Ok(Some(mid));
                }
                stack.push((mid, hi));
                stack.push((lo, mid));
            }
        }
        Ok(None)
    }

    /// Where `prop` is zero over `over`, found the pin's way, by samples and Newton with no
    /// proof: the Sample arm of a caller's fork whose Prove arm is
    /// [`Curve::property_zeros`] (row PF4258; the caller names the site's `Owed` kind). The
    /// pin's `GlobalPropertyAnalysis` local solve (`CurvePropertyGs::local_solve_branch`,
    /// `local_property_analysis`): on each piece (the curve's breaks, as the certified
    /// search's), Newton ([`LocalSolve1d`], desired accuracy `SM_EFF_ZERO_SQ`, accepted
    /// within `tol`) from the guesses at the piece's middle, ends and quarters, in the pin's
    /// order; three guesses that are themselves zeros make the whole piece a stretch within
    /// the tolerance (the pin's Range solution), given as its two ends. Beyond the pin, a sign
    /// change of `F` between two of the guesses is halved to adjacent floats as the certified
    /// search's crossings are, so that a crossing Newton walks past is not missed; and a sign
    /// change of `F` across a break, read from inside the two pieces that meet there, is a
    /// zero at the break (row PF4333; the pin reads breaks only for its angle and plane
    /// properties). Every
    /// answer is a sample: not proved, and a zero between two guesses of one sign may be
    /// missed. In increasing order, each kept once.
    ///
    /// # Errors
    ///
    /// Those of [`Curve::property_zeros`]; one unit of the budget per piece.
    pub fn property_zeros_sampled(
        &self,
        over: Extent1d,
        prop: Property,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<f64>> {
        let tol = tolerance(tol)?;
        if !prop.sizes_finite() {
            return Err(PropertyError::Tolerance { tol: f64::NAN });
        }
        let cuts = pieces(self, over)?;
        let s = Search {
            curve: self,
            prop,
            about: prop.about(),
            tol,
        };
        let mut out = Vec::new();
        // `F` read from inside the piece before at its high end
        let mut before: Option<f64> = None;
        for w in cuts.windows(2) {
            let [a, b] = *w else { continue };
            charge(budget, stop)?;
            // A spline's piece is read as a curve of its own, from its start: far from the
            // parameter 0 a short one holds few floats or none to read it at.
            // perf: a copy of the piece's own points, beside some fifty readings of it
            let ends = match self.piece_from(a, b) {
                Some(piece) => {
                    let from = out.len();
                    let s = Search { curve: &piece, ..s };
                    let ends = s.sampled_piece(0.0, b - a, &mut out);
                    for t in out.iter_mut().skip(from) {
                        *t = (a + *t).min(b);
                    }
                    ends
                }
                None => s.sampled_piece(a, b, &mut out),
            };
            // row PF4333: `F` changing sign across the break between two pieces (a curvature
            // that jumps at a knot where the curve is only tangent-continuous) crosses zero
            // at the break; the guesses of either piece read only their own side, so the
            // break is compared from both (no further evaluation). The certified search
            // ([`Curve::property_zeros`]) reports such a break only where an enclosure there
            // happens to hold zero (T-4812's Fillet3 edge: one of its two)
            if let (Some(lo), Some([hi, _])) = (before, ends)
                && lo != 0.0
                && hi != 0.0
                && (lo > 0.0) != (hi > 0.0)
            {
                out.push(a);
            }
            before = ends.map(|[_, high]| high);
        }
        out.sort_by(f64::total_cmp);
        // one zero reached from several guesses, or from both sides of a break: kept once
        // (the pin's `IdenticalSolutions` reads parameters within `SM_EFF_ZERO` as one)
        out.dedup_by(|x, y| (*x - *y).abs() <= EFF_ZERO);
        Ok(out)
    }

    /// [`Curve::property_zeros`] up to the first place, in increasing order, where `F` is
    /// proved positive: for a caller to whom that is the answer (the curve check's test 14,
    /// [`crate::ShapeCheck`], where `F > 0` is a radius below its tolerance). The search
    /// walks `over` in increasing order, so everything before the piece it is in is decided.
    /// Where a piece that does not separate its zeros (its slope's enclosure holds zero) reads
    /// `F > 0` at its middle, the search ends there with a last [`Zero::At`]: the crossing
    /// between the piece's start and its middle, halved to adjacent floats as the search's
    /// own crossings are, where `F` is proved negative at that start; else the middle itself.
    /// A range with no such reading is searched whole, as [`Curve::property_zeros`].
    ///
    /// Row `PF3293`: beside a speed that falls near zero (a cubic whose end handle stops
    /// 1e-9 short of its end point) the radius is a quotient of near-parallel partials, so
    /// its enclosure over a piece loses to cancellation at every width and holds zero; the
    /// search then split to the float without end, over a stretch where the radius is well
    /// below its tolerance at every point read.
    ///
    /// # Errors
    ///
    /// Those of [`Curve::property_zeros`].
    pub fn property_zeros_to_positive(
        &self,
        over: Extent1d,
        prop: Property,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Zero>> {
        self.zeros_in(over, prop, tol, Seek::ToPositive, budget, stop)
    }

    /// [`Curve::property_zeros`], and with them every stretch over which the property stays within
    /// `tol` though it has no zero there: a line from rounded points runs at `1e-13` to the plane
    /// it lies in all along, which is proved not to be zero. What is given as such a stretch is
    /// within `2 tol`; what is within `tol` is given but where the property changes one way only and
    /// leaves the tolerance on the same piece.
    ///
    /// # Errors
    ///
    /// Those of [`Curve::property_zeros`].
    pub(crate) fn property_level(
        &self,
        over: Extent1d,
        prop: Property,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Zero>> {
        self.zeros_in(over, prop, tol, Seek::Level, budget, stop)
    }

    /// Where a zero found at `t` ([`Zero::At`]) lies, out to where the property is proved to have a
    /// sign on either side, or to `ends` (inside `over`'s breaks but for `t` itself, which may be
    /// one); and whether it is proved to change its sign there once. `t` is halved to by the
    /// property as computed: where that goes through zero slowly its rounding covers a range.
    pub(crate) fn crossing_within(
        &self,
        t: f64,
        prop: Property,
        [first, last]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<([f64; 2], bool)> {
        let s = Search {
            curve: self,
            prop,
            about: prop.about(),
            tol: 0.0,
        };
        let units = enclosure_units(self);
        let mut found = [(t, None, None); 2];
        for (side, end) in found.iter_mut().zip([first, last]) {
            let (a, b) = (t.min(end), t.max(end));
            let mut step = if end < t {
                t - t.next_down()
            } else {
                t.next_up() - t
            };
            while side.0 != end && side.1.is_none() {
                charge_units(budget, stop, units)?;
                side.0 = if end < t {
                    (t - step).max(end)
                } else {
                    (t + step).min(end)
                };
                side.1 = sign(s.at_ivl(side.0, a, b).f);
                step *= 2.0;
            }
            if side.0 != t {
                charge_units(budget, stop, units)?;
                side.2 = sign(s.over(side.0.min(t), side.0.max(t)).slope);
            }
        }
        let [(lo, f, down), (hi, g, up)] = found;
        let turns = f.is_some() && g.is_some() && f != g && down.is_some() && down == up;
        Ok(([lo, hi], turns))
    }

    /// [`Curve::property_zeros`], or what `seek` says.
    fn zeros_in(
        &self,
        over: Extent1d,
        prop: Property,
        tol: f64,
        seek: Seek,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Zero>> {
        let tol = tolerance(tol)?;
        if !prop.sizes_finite() {
            return Err(PropertyError::Tolerance { tol: f64::NAN });
        }
        let cuts = pieces(self, over)?;
        let s = Search {
            curve: self,
            prop,
            about: prop.about(),
            tol,
        };
        // A range that closes on itself (a whole circle) ends where it starts: its last end is
        // its first, asked once.
        let closes = (self.point(over.max()) - self.point(over.min())).length() <= tol;
        let mut out = Vec::new();
        let n = cuts.len().saturating_sub(1);
        for (i, w) in cuts.windows(2).enumerate() {
            let [a, b] = *w else { continue };
            let ended = s.piece(
                a,
                b,
                [true, !(closes && i + 1 == n)],
                seek,
                budget,
                stop,
                &mut out,
            )?;
            if ended {
                break;
            }
        }
        Ok(joined(out))
    }

    /// Every place over `over` where the tangent is square to one of the coordinate axes: the
    /// zeros of [`Property::Across`] each axis, joined (the pin's `XyzNormal`, the zeros of
    /// the product of the tangent's coordinates). An axis the tangent is square to over the
    /// whole range (a curve in a coordinate plane) is left out, as the pin left out a
    /// coordinate that is zero with its derivative.
    ///
    /// # Errors
    ///
    /// Those of [`Curve::property_zeros`].
    pub fn across_axes_zeros(
        &self,
        over: Extent1d,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Zero>> {
        let mut out = Vec::new();
        for axis in [UnitVec3::X, UnitVec3::Y, UnitVec3::Z] {
            let zeros = self.property_zeros(over, Property::Across(axis), tol, budget, stop)?;
            if zeros != [Zero::Along(over)] {
                out.extend(zeros);
            }
        }
        Ok(joined(out))
    }

    /// Where a circle tangent to the line through `at` along `dir`, at `at`, is tangent to the
    /// curve over `over` too (the pin's `TangentToCircle`): the zeros of
    /// [`Property::TangentCircle`] along `dir` where the curve's tangent line and the line
    /// meet ahead of both points or behind both, and along `-dir` where they meet ahead of one
    /// and behind the other (parallel lines: along `-dir` where the tangents oppose). The pin
    /// evaluates one function that flips between the two at those places, so it jumps there;
    /// here each branch is searched whole (its zeros certified) and a zero kept only on its
    /// own side of the flip, read at the zero's middle.
    ///
    /// # Errors
    ///
    /// Those of [`Curve::property_zeros`].
    pub fn tangent_circles(
        &self,
        over: Extent1d,
        at: Point3,
        dir: UnitVec3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Zero>> {
        let mut out = Vec::new();
        for flipped in [false, true] {
            let dir_b = if flipped { -dir } else { dir };
            let prop = Property::TangentCircle { at, dir: dir_b };
            for z in self.property_zeros(over, prop, tol, budget, stop)? {
                let t = 0.5 * z.start() + 0.5 * z.end();
                let jet = self.jet::<1>(t, Approach::Above);
                let [d] = jet.d;
                let flip = match line_line_closest_point(at, dir.as_vec(), jet.point, d) {
                    Some((s0, s1)) => s0 * s1 < 0.0,
                    None => d.dot(dir.as_vec()) < 0.0,
                };
                if flip == flipped {
                    out.push(z);
                }
            }
        }
        out.sort_by(|x, y| x.start().total_cmp(&y.start()));
        Ok(joined(out))
    }

    /// The stretches of `over` above the plane through `origin` with normal `normal`, by more
    /// than `tol` at their middles: the pin's `PlaneClassify`, which cuts the range at the
    /// plane's crossings ([`Property::Plane`]) and keeps the pieces whose middle is above.
    ///
    /// # Errors
    ///
    /// Those of [`Curve::property_zeros`].
    pub fn above_plane(
        &self,
        over: Extent1d,
        origin: Point3,
        normal: UnitVec3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Extent1d>> {
        let zeros =
            self.property_zeros(over, Property::Plane { origin, normal }, tol, budget, stop)?;
        let mut out = Vec::new();
        let mut from = over.min();
        let piece = |t1: f64, t2: f64, out: &mut Vec<Extent1d>| {
            let mid = 0.5 * t1 + 0.5 * t2;
            let p = self.point(mid);
            if (p - origin).dot(normal.as_vec()) > tol {
                out.extend(extent(t1, t2));
            }
        };
        for z in &zeros {
            piece(from, z.start(), &mut out);
            from = z.end();
        }
        piece(from, over.max(), &mut out);
        Ok(out)
    }

    /// The least value of `measure` over `over`, within `gap` of the truth (module docs).
    ///
    /// # Errors
    ///
    /// Those of [`Curve::property_zeros`], with `gap` as the tolerance.
    pub fn least(
        &self,
        over: Extent1d,
        measure: Measure,
        gap: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Extreme> {
        extreme(self, over, measure, gap, false, budget, stop)
    }

    /// The greatest value of `measure` over `over`, within `gap` of the truth (module docs).
    ///
    /// # Errors
    ///
    /// Those of [`Curve::least`].
    pub fn greatest(
        &self,
        over: Extent1d,
        measure: Measure,
        gap: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Extreme> {
        extreme(self, over, measure, gap, true, budget, stop)
    }
}

/// What a search over a range is after.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Seek {
    /// The zeros ([`Curve::property_zeros`]).
    Zeros,
    /// Those up to the first middle read positive ([`Curve::property_zeros_to_positive`]).
    ToPositive,
    /// The zeros and the stretches within the tolerance ([`Curve::property_level`]).
    Level,
}

impl Search<'_> {
    /// The zeros in the piece `[a, b]` (inside one break), into `out`; its ends are asked as
    /// zeros to rounding ([`Self::end_zeros`]) where `ends` says. With [`Seek::ToPositive`], ends
    /// at the first middle read positive ([`Curve::property_zeros_to_positive`]) and answers
    /// `true`.
    #[allow(clippy::too_many_arguments)]
    fn piece(
        &self,
        a: f64,
        b: f64,
        ends: [bool; 2],
        seek: Seek,
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Vec<Zero>,
    ) -> Result<bool> {
        let first = out.len();
        // Right halves wait under left ones, so the zeros come out in order.
        let mut stack = vec![(a, b)];
        let units = enclosure_units(self.curve);
        while let Some((lo, hi)) = stack.pop() {
            charge_units(budget, stop, units)?;
            let e = self.over(lo, hi);
            if !self.touch_within(e.touch) {
                continue;
            }
            if !holds_zero(e.f) {
                if seek == Seek::Level && e.f.mig() <= self.tol {
                    let mid = 0.5 * lo + 0.5 * hi;
                    let near = |f: Ivl| f.mag() <= 2.0 * self.tol;
                    if near(e.f) || near(self.centred(&e, lo, mid, hi, a, b)) {
                        out.extend(extent(lo, hi).map(Zero::Along));
                    } else if holds_zero(e.slope) && lo < mid && mid < hi {
                        stack.push((mid, hi));
                        stack.push((lo, mid));
                    }
                }
                continue;
            }
            let inside = |f: Ivl| -self.tol <= f.lo && f.hi <= self.tol;
            if !holds_zero(e.slope) {
                // within the tolerance before monotone: a span lying in a plane but for
                // rounding falls by a few ulps along it, which is no crossing
                if e.touch.is_none() && inside(e.f) {
                    out.extend(extent(lo, hi).map(Zero::Along));
                } else {
                    self.monotone(lo, hi, a, b, out);
                }
                continue;
            }
            let mid = 0.5 * lo + 0.5 * hi;
            if seek == Seek::ToPositive && e.touch.is_none() && lo < mid && mid < hi {
                // perf: one more reading a piece that does not separate its zeros.
                let m = self.at_ivl(mid, a, b);
                if m.f.lo > 0.0 {
                    let t = if self.at_ivl(lo, a, b).f.hi < 0.0 {
                        self.crossing(lo, mid, a, b, false)
                    } else {
                        mid
                    };
                    out.push(Zero::At(t));
                    return Ok(true);
                }
            }
            let within = match e.touch {
                Some(g) => g.hi <= self.tol * self.tol,
                None => inside(e.f) || inside(self.centred(&e, lo, mid, hi, a, b)),
            };
            if within {
                out.extend(extent(lo, hi).map(Zero::Along));
                continue;
            }
            if !(lo < mid && mid < hi) {
                out.push(Zero::Near(mid.clamp(lo, hi)));
                continue;
            }
            stack.push((mid, hi));
            stack.push((lo, mid));
        }
        self.end_zeros(a, b, ends, first, out);
        Ok(false)
    }

    /// The ends of the piece `[a, b]` that are zeros to rounding but were not found, added to
    /// `out` (whose zeros from `first` on are the piece's). The float at a piece's end stands
    /// for the curve's own end or break (an arc's pi or 2 pi), where `F` may be zero though
    /// its value at the float is not: a half circle's end at the float nearest 2 pi is 2.4e-16
    /// times its radius off the plane through its ends, one sign with the rest of the piece,
    /// so the search finds no crossing there. An end counts when `F` enclosed over the
    /// float's rounding (its relative epsilon either side, through the slope enclosed there)
    /// holds zero and lies within the tolerance, and any touch value is within it too. An end
    /// a found zero already reaches (within that rounding) is not added again, and a break
    /// shared by two pieces, added by both at one parameter, is kept once by [`joined`].
    fn end_zeros(&self, a: f64, b: f64, ends: [bool; 2], first: usize, out: &mut Vec<Zero>) {
        for (t, ask) in [a, b].into_iter().zip(ends) {
            if !ask {
                continue;
            }
            let u = t.abs() * f64::EPSILON;
            let found = out
                .get(first..)
                .unwrap_or_default()
                .iter()
                .any(|z| z.start() - 4.0 * u <= t && t <= z.end() + 4.0 * u);
            if found {
                continue;
            }
            let e = self.at_ivl(t, a, b);
            let near = e.f + e.slope * Ivl::new(-u, u);
            if holds_zero(near)
                && -self.tol <= near.lo
                && near.hi <= self.tol
                && self.touch_within(e.touch)
            {
                out.push(Zero::At(t));
            }
        }
    }

    /// `F` over `[lo, hi]` in the centred form `F(m) + F'(m) (t - m) + F''(ξ)/2 (t - m)²`
    /// (Taylor with the Lagrange remainder, `m` the middle): its width shrinks as the cube
    /// of the piece's where the plain enclosure `e.f` shrinks only as the piece, so a
    /// property that is zero along a stretch (a circle's `Foot` at its centre) is proved
    /// within the tolerance on pieces of about its cube root, not of its size.
    fn centred(&self, e: &Encl, lo: f64, mid: f64, hi: f64, a: f64, b: f64) -> Ivl {
        let at = self.at_ivl(mid, a, b);
        let dt = Ivl::new(lo, hi) - Ivl::from(mid);
        at.f + at.slope * dt + e.half_bend * (dt * dt)
    }

    /// The zero of `F` in `[lo, hi]`, over which `F` is monotone, if any.
    fn monotone(&self, lo: f64, hi: f64, a: f64, b: f64, out: &mut Vec<Zero>) {
        let (el, eh) = (self.at_ivl(lo, a, b), self.at_ivl(hi, a, b));
        let found = match (sign(el.f), sign(eh.f)) {
            (Some(x), Some(y)) if x == y => return,
            (Some(x), Some(_)) => Some(self.crossing(lo, hi, a, b, x)),
            // An end whose value holds zero: the zero is there (or a float away).
            (None, _) => Some(lo),
            (_, None) => Some(hi),
        };
        if let Some(t) = found {
            let at = self.at_ivl(t, a, b);
            if self.touch_within(at.touch) {
                out.push(Zero::At(t));
            }
        }
    }
}

/// `zeros` in order, stretches that meet joined, and a point inside a stretch (or equal to
/// another point) dropped; a proved zero is kept over a not-ruled-out one at one parameter.
fn joined(mut zeros: Vec<Zero>) -> Vec<Zero> {
    zeros.sort_by(|x, y| x.start().total_cmp(&y.start()));
    let mut out: Vec<Zero> = Vec::with_capacity(zeros.len());
    for z in zeros {
        let Some(last) = out.last_mut() else {
            out.push(z);
            continue;
        };
        match (*last, z) {
            (Zero::Along(e), _) if z.start() <= e.max() => {
                if z.end() > e.max()
                    && let Some(e) = extent(e.min(), z.end())
                {
                    *last = Zero::Along(e);
                }
            }
            (Zero::At(s) | Zero::Near(s), Zero::Along(e)) if s >= e.min() => *last = z,
            (Zero::Near(s), Zero::At(t)) if s == t => *last = z,
            (Zero::At(s) | Zero::Near(s), Zero::At(t) | Zero::Near(t)) if s == t => {}
            _ => out.push(z),
        }
    }
    out
}

// ---- extremes --------------------------------------------------------------------------------

/// A piece waiting in [`extreme`]'s heap, least bound first (a total order: bound, then
/// sequence).
struct Waiting {
    bound: f64,
    seq: u64,
    lo: f64,
    hi: f64,
    a: f64,
    b: f64,
}

impl PartialEq for Waiting {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for Waiting {}
impl PartialOrd for Waiting {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Waiting {
    fn cmp(&self, o: &Self) -> Ordering {
        // BinaryHeap is a max-heap: the least bound is the greatest.
        o.bound
            .total_cmp(&self.bound)
            .then_with(|| o.seq.cmp(&self.seq))
    }
}

#[allow(clippy::too_many_arguments)]
/// The pin's `CurvePropertyEfo::evaluate` for its radius of curvature measures (#23671):
/// where the curve stops (exactly zero speed) at an end of a piece, `κ = |C' × C''| / |C'|³`
/// is `0 / 0` there and its enclosures next to it hold every value, so the search could only
/// spend its budget. At an ordinary cusp (`C''` and `C'''` apart by more than the pin's
/// `EFF_ZERO` of their lengths) the radius goes to zero as `2 |h| |C''|³ / |C'' × C'''|`, so
/// the greatest curvature is infinite there (the first such cusp is the answer); any other
/// stop, and any stop under the least curvature, is refused [`PropertyError::Stationary`].
/// `Ok(None)` where the curve stops at no end of a piece.
fn stops(curve: &Curve, cuts: &[f64], greatest: bool) -> Result<Option<Extreme>> {
    let mut stop = None;
    for w in cuts.windows(2) {
        let [a, b] = *w else { continue };
        for (t, side) in [(a, Approach::Above), (b, Approach::Below)] {
            let d = curve.jet_over::<f64, 5>(t, side).d;
            if d[0] != Vec3::ZERO {
                continue;
            }
            let cross = d[1].cross(d[2]).length();
            let scale = d[1].length() * d[2].length();
            let cusp = cross.is_finite() && scale.is_finite() && cross > EFF_ZERO * scale;
            if greatest && cusp {
                return Ok(Some(Extreme {
                    at: t,
                    value: f64::INFINITY,
                }));
            }
            stop.get_or_insert(t);
        }
    }
    match stop {
        Some(at) => Err(PropertyError::Stationary { at }),
        None => Ok(None),
    }
}

fn extreme(
    curve: &Curve,
    over: Extent1d,
    measure: Measure,
    gap: f64,
    greatest: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Extreme> {
    let gap = tolerance(gap)?;
    if !measure.defined() {
        return Err(PropertyError::Tolerance { tol: f64::NAN });
    }
    let units = enclosure_units(curve);
    let cuts = pieces(curve, over)?;
    if matches!(measure, Measure::Curvature)
        && let Some(cusp) = stops(curve, &cuts, greatest)?
    {
        return Ok(cusp);
    }
    let about = measure.about();
    // Minimise `g`, the measure or its negation.
    let point = |t: f64, a: f64, b: f64| -> f64 {
        let side = if t >= b && t > a {
            Approach::Below
        } else {
            Approach::Above
        };
        let v = measure.value(&frame_at(curve, t, side, about)).v;
        if greatest { -v } else { v }
    };
    let enclose = |lo: f64, hi: f64| -> (Ivl, Ivl) {
        let v = measure.value(&frame_over(curve, lo, hi, about));
        if greatest { (-v.v, -v.d) } else { (v.v, v.d) }
    };
    let mut best: Option<(f64, f64)> = None;
    let meet = |t: f64, g: f64, best: &mut Option<(f64, f64)>| {
        if g.is_finite() && best.is_none_or(|(_, v)| g < v) {
            *best = Some((t, g));
        }
    };
    let mut heap = BinaryHeap::new();
    let mut seq = 0_u64;
    for w in cuts.windows(2) {
        let [a, b] = *w else { continue };
        meet(a, point(a, a, b), &mut best);
        meet(b, point(b, a, b), &mut best);
        heap.push(Waiting {
            bound: f64::NEG_INFINITY,
            seq,
            lo: a,
            hi: b,
            a,
            b,
        });
        seq += 1;
    }
    while let Some(w) = heap.pop() {
        let incumbent = best.map_or(f64::INFINITY, |(_, v)| v);
        if w.bound >= incumbent - gap {
            break;
        }
        charge_units(budget, stop, units)?;
        let (g, slope) = enclose(w.lo, w.hi);
        let mid = 0.5 * w.lo + 0.5 * w.hi;
        meet(mid, point(mid, w.a, w.b), &mut best);
        let incumbent = best.map_or(f64::INFINITY, |(_, v)| v);
        // A NaN bound keeps the piece: `!(lo >= ..)`.
        if g.lo >= incumbent - gap || !holds_zero(slope) {
            continue;
        }
        if !(w.lo < mid && mid < w.hi) {
            continue;
        }
        let bound = if g.lo.is_nan() {
            f64::NEG_INFINITY
        } else {
            g.lo
        };
        for (lo, hi) in [(w.lo, mid), (mid, w.hi)] {
            heap.push(Waiting {
                bound,
                seq,
                lo,
                hi,
                a: w.a,
                b: w.b,
            });
            seq += 1;
        }
    }
    let (at, g) = best.ok_or(PropertyError::Range { over })?;
    Ok(Extreme {
        at,
        value: if greatest { -g } else { g },
    })
}
