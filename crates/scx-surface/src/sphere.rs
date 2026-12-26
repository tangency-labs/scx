// Written for solidcorex. Apache-2.0.
//! The sphere `S(u, v) = O + r cos lat(v) D(u) + r sin lat(v) Z`, in the pin's uv (research
//! 63 D13).
//!
//! Layout, read from the pin (`surface/sphere.rs`, `new` and `make_nurb`): `u` is four
//! quarter arcs from `X` over `[0, 1]`; `v` is the latitude in two quarter arcs from the south
//! pole (`v = 0`) to the north pole (`v = 1`).

use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::ring::Ring;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::Pole;
use crate::common::{Axes, AxesAt, check_lengths, unit};
use crate::error::{Size, SurfaceError, positive};
use crate::invert::{self, Closest, Inversion, Periods};
use crate::to_nurbs::{Dir, Reach, build};
use scx_curve::arcs::Arcs;
use scx_num::jet::SurfaceJet;

/// The `u` direction: a turn over `[0, 1]`.
pub(crate) const U: Arcs = Arcs::turn(1.0);
/// The `v` direction: the latitude over `[0, 1]`.
pub(crate) const V: Arcs = Arcs::half();

/// A sphere about the frame's origin, poles on its z axis.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sphere {
    frame: Frame,
    radius: f64,
    sense: Sense,
}

impl Sphere {
    /// The sphere of `radius` about `frame`'s origin, `u = 0` on its x axis and the south
    /// pole (`v = 0`) at `-r Z`.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::NotFinite`], [`SurfaceError::Negative`] or
    /// [`SurfaceError::Degenerate`] (zero: a point) for the radius; all `Refused`.
    pub fn new(frame: Frame, radius: Length, sense: Sense) -> Result<Self, SurfaceError> {
        let radius = positive(Size::Radius, radius.mm())?;
        Ok(Self {
            frame,
            radius,
            sense,
        })
    }

    /// The frame.
    #[must_use]
    pub const fn frame(&self) -> &Frame {
        &self.frame
    }

    /// The radius.
    #[must_use]
    pub const fn radius(&self) -> Length {
        Length::from_mm(self.radius)
    }

    /// Whether the polar axis is the frame's z or its opposite (D14).
    #[must_use]
    pub const fn sense(&self) -> Sense {
        self.sense
    }

    /// The same sizes on `frame` in `sense`: the edits' rebuild of a validated kind (the
    /// sizes are unchanged, so nothing is checked again).
    pub(crate) const fn placed(&self, frame: Frame, sense: Sense) -> Self {
        Self {
            frame,
            sense,
            ..*self
        }
    }

    pub(crate) fn axes(&self) -> Axes {
        Axes::new(&self.frame, self.sense)
    }

    /// `S(u, v)`.
    #[must_use]
    pub fn point(&self, uv: Point2) -> Point3 {
        let cs = U.cos_sin(uv.x, U.piece(uv.x, Approach::Above));
        let (cl, sl) = V.cos_sin(uv.y, V.piece(uv.y, Approach::Above));
        self.axes().at(cs, self.radius * cl, self.radius * sl)
    }

    /// `S(u, v)` in any ring (01 C10), with the formulas of the arcs that hold `near`.
    #[must_use]
    pub fn eval<T: Ring>(&self, u: T, v: T, near: Point2) -> Point3<T> {
        let cs = U.cos_sin(u, U.piece(near.x, Approach::Above));
        let (radius, height) = self.meridian(v, near.y);
        self.axes().at_in(cs, radius, height)
    }

    /// Signed radius and axial height on the arc containing `near`.
    pub(crate) fn meridian<T: Ring>(&self, v: T, near: f64) -> (T, T) {
        let (cl, sl) = V.cos_sin(v, V.piece(near, Approach::Above));
        let r = T::lift(self.radius);
        (r * cl, r * sl)
    }

    /// The point at each of `uv`, into `out`: `out[i]` is `point(uv[i])`, bit for bit (a NaN
    /// is a NaN; Rust leaves its sign and payload open).
    ///
    /// # Panics
    ///
    /// If `uv` and `out` differ in length.
    pub fn eval_many(&self, uv: &[Point2], out: &mut [Point3]) {
        check_lengths(uv, out);
        for (o, &p) in out.iter_mut().zip(uv) {
            *o = self.point(p);
        }
    }

    /// The partials up to total order `D`; at a break, `side` picks the arc in each
    /// direction.
    #[must_use]
    pub fn jet<const D: usize>(&self, uv: Point2, side: [Approach; 2]) -> SurfaceJet<Vec3, D> {
        self.jet_on(&self.axes().at_u(&U.trig::<D>(uv.x, side[0])), uv, side)
    }

    /// [`Self::jet`] on the sphere's axes at `uv.x` (XT13: what a run of samples at one `u`
    /// shares).
    pub(crate) fn jet_on<const D: usize>(
        &self,
        axes: &AxesAt<D>,
        uv: Point2,
        side: [Approach; 2],
    ) -> SurfaceJet<Vec3, D> {
        let lat = V.trig::<D>(uv.y, side[1]);
        let r = self.radius;
        axes.jet(|j| {
            let (c, s) = lat.nth(j);
            (r * c, r * s)
        })
    }

    /// The unit normal, outward for [`Sense::Forward`]: along `S_u x S_v`, and at a pole,
    /// where that vanishes, its limit (the sphere is smooth there: `-Z` at `v = 0`, `+Z` at
    /// `v = 1`, times the sense).
    #[must_use]
    pub fn normal(&self, uv: Point2) -> UnitVec3 {
        // S_u x S_v = r^2 cos(lat) phi' lat' s (cos(lat) D + sin(lat) Z) for the sense s. On
        // the domain cos(lat) >= 0, and the bracket is the outward normal, poles included;
        // past the poles the arcs run back over the sphere and the cross product turns.
        let (cl, sl) = V.cos_sin(uv.y, V.piece(uv.y, Approach::Above));
        let cs = U.cos_sin(uv.x, U.piece(uv.x, Approach::Above));
        let axes = self.axes();
        let n = (axes.radial(cs) * cl + axes.z * sl) * self.outward(cl);
        unit(n, self.frame.z())
    }

    /// `1` where [`Self::normal`] points out of the ball, `-1` where it points in, at a latitude
    /// of cosine `cl`: the sense, turned past a pole.
    fn outward(&self, cl: f64) -> f64 {
        self.sense.sign() * if cl < 0.0 { -1.0 } else { 1.0 }
    }

    /// The curvature about [`Self::normal`], one in every direction and at the poles too:
    /// `-1/r` where the normal points out of the ball. Read from the chart, not from a placed
    /// point, which far from the origin rounds to the ball's centre.
    pub(crate) fn curvature(&self, uv: Point2) -> f64 {
        let (cl, _) = V.cos_sin(uv.y, V.piece(uv.y, Approach::Above));
        -self.outward(cl) / self.radius
    }

    /// The poles: the iso lines `v = 0` (at `O - r Z`) and `v = 1` (at `O + r Z`).
    #[must_use]
    pub fn poles(&self) -> [Pole; 2] {
        let axes = self.axes();
        [
            Pole {
                v: 0.0,
                point: axes.o + axes.z * -self.radius,
            },
            Pole {
                v: 1.0,
                point: axes.o + axes.z * self.radius,
            },
        ]
    }

    /// The domain: `u` periodic over `[0, 1]`, `v` the range `[0, 1]`.
    #[must_use]
    pub fn domain(&self) -> UvDomain {
        let u = ParamDomain::periodic(1.0, 0.0).unwrap_or(ParamDomain::Unbounded);
        let v = Extent1d::new(0.0, 1.0).map_or(ParamDomain::Unbounded, ParamDomain::Bounded);
        UvDomain::new(u, v)
    }

    /// What each direction of an image may span ([`crate::to_nurbs::admit`]): one
    /// turn, and the half turn.
    pub(crate) const REACHES: [Reach; 2] = [Reach::Arcs(U), Reach::Arcs(V)];

    /// The exact rational image over `over`, in the same uv (63 §4.2, §4.8; D4, D13): the
    /// NURBS surface at `uv` is `point(uv)` within the rounding of its control data. Degree 2 in both directions, one span per quarter arc or its part.
    ///
    /// # Errors
    ///
    /// `Refused`: [`SurfaceError::EmptyExtent`] for an extent that is a single value along a
    /// direction, and [`SurfaceError::OutsideDomain`] for one that leaves the domain (`u` longer than a turn past the rounding of its ends, or `v` outside `[0, 1]`, past a pole).
    /// [`SurfaceError::Nurbs`] only on overflow, for sizes near the largest double.
    pub fn to_nurbs(&self, over: &Extent2d) -> Result<NurbsSurface<3>, SurfaceError> {
        self.image_about(over, 0.0)
    }

    /// [`Sphere::to_nurbs`], an end of `over` past a quarter arc's end on that arc where it stays
    /// within the angle `apart` of the surface at the same uv ([`Dir::new`]).
    pub(crate) fn image_about(
        &self,
        over: &Extent2d,
        apart: f64,
    ) -> Result<NurbsSurface<3>, SurfaceError> {
        let [ru, rv] = Self::REACHES;
        let u = Dir::new(ParamAxis::U, over.x_interval(), ru, apart)?;
        let v = Dir::new(ParamAxis::V, over.y_interval(), rv, apart)?;
        let axes = self.axes();
        build(u, v, true, |cs, (cl, sl)| {
            axes.at(cs, self.radius * cl, self.radius * sl)
        })
    }

    /// STEP's `(u, v)` at `uv`: longitude and latitude in radians.
    #[must_use]
    pub fn to_step(&self, uv: Point2) -> Point2 {
        Point2::new(U.angle(uv.x), V.angle(uv.y))
    }

    /// `uv` at STEP's `(u, v)`.
    #[must_use]
    pub fn from_step(&self, step: Point2) -> Point2 {
        Point2::new(U.parameter(step.x), V.parameter(step.y))
    }
}

impl Sphere {
    /// The nearest point to `p`: the radial foot along `p - O`; the pole on `p`'s side
    /// ([`Closest::AlongU`]) for `p` on the axis, and every point ([`Closest::Every`]) for
    /// `p` at the centre.
    #[must_use]
    pub fn closest(&self, p: Point3) -> Closest {
        let (x, y, z) = self.axes().local(p);
        let at = |uv: Point2| invert::foot(p, uv, self.point(uv));
        if x == 0.0 && y == 0.0 {
            if z == 0.0 {
                return Closest::Every {
                    distance: at(Point2::new(0.0, 0.0)).distance,
                };
            }
            let v = if z < 0.0 { 0.0 } else { 1.0 };
            return Closest::AlongU {
                v,
                distance: at(Point2::new(0.0, v)).distance,
            };
        }
        let rho = (x * x + y * y).sqrt();
        Closest::One(at(Point2::new(
            U.of_direction(x, y),
            V.of_direction(rho, z),
        )))
    }

    /// The nearest point to `p`, inside `domain` (`u` wrapped by its period, 1) or not
    /// (`None`: the whole sphere). At a pole the foot is at the domain's start in `u`; at
    /// the centre, at the domain's start.
    #[must_use]
    pub fn invert(&self, p: Point3, domain: Option<&Extent2d>) -> Inversion<Point2> {
        let periods = Periods {
            u: Some(1.0),
            v: None,
        };
        invert::invert(self.closest(p), periods, domain, |uv| {
            invert::foot(p, uv, self.point(uv))
        })
    }
}
