// Written for solidcorex. Apache-2.0.
//! The cylinder `S(u, v) = O + r D(u) + v Z`, in the pin's uv (research 63 D13).
//!
//! Layout, read from the pin (`surface/cone/p1.rs`, `new_cylinder_unbounded`;
//! `nurbs/b_spline_surface/p2.rs`, `create_surf_of_revolution_with_line_vector`): `u` is the
//! sweep circle reparameterised by arc length, four quarter arcs from `X` over
//! `[0, 2 pi r]` with breaks at `k pi r / 2`; `v` is the height along `Z`.

use core::f64::consts::{PI, TAU};

use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::common::{Axes, AxesAt, check_lengths, linear, unit};
use crate::error::{Size, SurfaceError, positive};
use crate::invert::{self, Closest, Inversion, Periods};
use crate::to_nurbs::{Dir, Reach, build};
use scx_curve::arcs::Arcs;
use scx_num::jet::SurfaceJet;

/// A circular cylinder about the frame's z axis.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cylinder {
    frame: Frame,
    radius: f64,
    sense: Sense,
}

impl Cylinder {
    /// The cylinder of `radius` about `frame`'s z axis, `u = 0` on its x axis.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::NotFinite`], [`SurfaceError::Negative`] or
    /// [`SurfaceError::Degenerate`] (zero: a line) for the radius; all `Refused`.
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

    /// Whether the axis is the frame's z or its opposite (D14).
    #[must_use]
    pub const fn sense(&self) -> Sense {
        self.sense
    }

    /// The period of `u`, `2 pi r`.
    fn period(&self) -> f64 {
        2.0 * PI * self.radius
    }

    /// The angle direction: `u` is these arcs' parameter of the angle about the axis.
    #[must_use]
    pub fn arcs(&self) -> Arcs {
        Arcs::turn(self.period())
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
        let a = self.arcs();
        let cs = a.cos_sin(uv.x, a.piece(uv.x, Approach::Above));
        self.axes().at(cs, self.radius, uv.y)
    }

    /// `S(u, v)` in any ring (01 C10), with the formula of the arc that holds `near.x`: exact
    /// on that arc, and its analytic continuation off it.
    #[must_use]
    pub fn eval<T: Ring>(&self, u: T, v: T, near: Point2) -> Point3<T> {
        let a = self.arcs();
        let cs = a.cos_sin(u, a.piece(near.x, Approach::Above));
        self.axes().at_in(cs, T::lift(self.radius), v)
    }

    /// The point at each of `uv`, into `out`: `out[i]` is `point(uv[i])`, bit for bit (a NaN
    /// is a NaN; Rust leaves its sign and payload open).
    ///
    /// # Panics
    ///
    /// If `uv` and `out` differ in length.
    pub fn eval_many(&self, uv: &[Point2], out: &mut [Point3]) {
        check_lengths(uv, out);
        let (a, axes) = (self.arcs(), self.axes());
        for (o, p) in out.iter_mut().zip(uv) {
            let cs = a.cos_sin(p.x, a.piece(p.x, Approach::Above));
            *o = axes.at(cs, self.radius, p.y);
        }
    }

    /// The partials up to total order `D`; at a break of `u`, `side[0]` picks the arc.
    #[must_use]
    pub fn jet<const D: usize>(&self, uv: Point2, side: [Approach; 2]) -> SurfaceJet<Vec3, D> {
        self.jet_on(&self.axes().at_u(&self.arcs().trig::<D>(uv.x, side[0])), uv)
    }

    /// [`Self::jet`] on the cylinder's axes at `uv.x` (XT13).
    pub(crate) fn jet_on<const D: usize>(
        &self,
        axes: &AxesAt<D>,
        uv: Point2,
    ) -> SurfaceJet<Vec3, D> {
        let r = self.radius;
        axes.jet(|j| (if j == 0 { r } else { 0.0 }, linear(uv.y, j)))
    }

    /// The unit normal, along `S_u x S_v`: outward for [`Sense::Forward`].
    #[must_use]
    pub fn normal(&self, uv: Point2) -> UnitVec3 {
        let a = self.arcs();
        let cs = a.cos_sin(uv.x, a.piece(uv.x, Approach::Above));
        let n = self.axes().radial(cs) * self.sense.sign();
        unit(n, self.frame.x())
    }

    /// The domain: `u` periodic over `[0, 2 pi r]`, `v` without ends.
    #[must_use]
    pub fn domain(&self) -> UvDomain {
        let u = ParamDomain::periodic(self.period(), 0.0).unwrap_or(ParamDomain::Unbounded);
        UvDomain::new(u, ParamDomain::Unbounded)
    }

    /// What each direction of an image over `over` may span ([`crate::to_nurbs::admit`]).
    /// `u` is a length: a box from loops whose ends were found from points at the frame's
    /// distance from the origin runs past the turn by the rounding of those coordinates
    /// (PF3011), so the turn's slack takes in the origin, the radius and the height.
    pub(crate) fn reaches(&self, over: &Extent2d) -> [Reach; 2] {
        let o = self.frame.origin();
        let height = over.y_interval();
        let far = o.x.abs().max(o.y.abs()).max(o.z.abs())
            + self.radius
            + height.min().abs().max(height.max().abs());
        [Reach::ArcsNear(self.arcs(), far), Reach::Any]
    }

    /// The exact rational image over `over`, in the same uv (63 §4.2, §4.8; D4, D13): the
    /// NURBS surface at `uv` is `point(uv)` within the rounding of its control data. Degree 2 in `u` (one span per quarter arc or its part), 1 in `v`.
    ///
    /// # Errors
    ///
    /// `Refused`: [`SurfaceError::EmptyExtent`] for an extent that is a single value along a
    /// direction, and [`SurfaceError::OutsideDomain`] for one that leaves the domain (`u` longer than the period `2 pi r`).
    /// [`SurfaceError::Nurbs`] only on overflow, for sizes near the largest double.
    pub fn to_nurbs(&self, over: &Extent2d) -> Result<NurbsSurface<3>, SurfaceError> {
        self.image_about(over, 0.0)
    }

    /// [`Cylinder::to_nurbs`], an end of `over` past a quarter arc's end on that arc where it stays
    /// within the angle `apart` of the surface at the same uv ([`Dir::new`]).
    pub(crate) fn image_about(
        &self,
        over: &Extent2d,
        apart: f64,
    ) -> Result<NurbsSurface<3>, SurfaceError> {
        let [ru, rv] = self.reaches(over);
        let u = Dir::new(ParamAxis::U, over.x_interval(), ru, apart)?;
        let v = Dir::new(ParamAxis::V, over.y_interval(), rv, apart)?;
        let axes = self.axes();
        build(u, v, true, |cs, (h, _)| axes.at(cs, self.radius, h))
    }

    /// Bounds of `|S_uu|`, `|S_uv|` and `|S_vv|` at every `uv`: `S_uu` is the radius times
    /// the arcs' second rate ([`Arcs::rates_most`]), the others are zero. So the image of a
    /// uv chord `(du, dv)` leaves the chord between its ends' points by at most an eighth of
    /// `M_uu du^2 + 2 M_uv |du dv| + M_vv dv^2` (PF1723).
    #[must_use]
    pub fn second_partials_most(&self) -> [f64; 3] {
        [
            self.radius * self.arcs().rates_most()[1] * (1.0 + 2.0 * f64::EPSILON),
            0.0,
            0.0,
        ]
    }

    /// STEP's `(u, v)` at `uv`: the angle in radians (continuous, not reduced to a turn) and
    /// the height.
    #[must_use]
    pub fn to_step(&self, uv: Point2) -> Point2 {
        Point2::new(self.arcs().angle(uv.x), uv.y)
    }

    /// `uv` at STEP's `(u, v)`.
    #[must_use]
    pub fn from_step(&self, step: Point2) -> Point2 {
        Point2::new(self.arcs().parameter(step.x), step.y)
    }

    /// A box in this cylinder's uv holding the radial feet of every point of the convex hull
    /// of `points` (a NURBS net's control points with positive weights: the hull holds the
    /// net's image), and whether that is less than half a turn. The box goes from the first
    /// of the points' angles to the last where they all stand on one side of a plane through
    /// the axis (the angles taken from the points' mean direction, so a net across the
    /// frame's x has one range of them), and all the way round where they do not; in height
    /// from the least to the greatest. `None` for no point, or one not finite.
    #[must_use]
    pub fn box_holding<I>(&self, points: I) -> Option<(Extent2d, bool)>
    where
        I: IntoIterator<Item = Point3>,
        I::IntoIter: Clone,
    {
        let points = points.into_iter();
        let f = self.frame;
        let (x, y) = (f.x().as_vec(), f.y().as_vec());
        let z = f.z().as_vec() * self.sense.sign();
        let local = || {
            points.clone().map(|q| {
                let d = q - f.origin();
                (d.dot(x), d.dot(y), d.dot(z))
            })
        };
        let (mx, my) = local().fold((0.0, 0.0), |(a, b), (x, y, _)| (a + x, b + y));
        let open = local().all(|(x, y, _)| x * mx + y * my > 0.0);
        let mid = fmath::atan2(my, mx);
        let over = Extent2d::hull(local().flat_map(|(x, y, v)| {
            let u = if open {
                let a = mid + fmath::atan2(mx * y - my * x, mx * x + my * y);
                [a, a]
            } else {
                [0.0, TAU]
            };
            u.map(|u| self.from_step(Point2::new(u, v)))
        }))?;
        Some((over, open))
    }
}

impl Cylinder {
    /// The nearest point to `p`: the radial foot at `p`'s angle and height, or the circle
    /// at `p`'s height ([`Closest::AlongU`]) for `p` on the axis.
    #[must_use]
    pub fn closest(&self, p: Point3) -> Closest {
        let (x, y, z) = self.axes().local(p);
        if x == 0.0 && y == 0.0 {
            let distance = invert::foot(p, Point2::new(0.0, z), self.point(Point2::new(0.0, z)));
            return Closest::AlongU {
                v: z,
                distance: distance.distance,
            };
        }
        let uv = Point2::new(self.arcs().of_direction(x, y), z);
        Closest::One(invert::foot(p, uv, self.point(uv)))
    }

    /// An enclosure of the height `v` [`Cylinder::closest`] gives for every point within
    /// `widen` of `b` on each coordinate (on the axis too), its rounding included
    /// ([`invert::dot_over`]).
    #[must_use]
    pub fn foot_height_over(&self, b: &Extent3d, widen: f64) -> Ivl {
        let a = self.axes();
        invert::dot_over(b, widen, a.o, a.z)
    }

    /// The nearest point to `p`, inside `domain` (`u` wrapped by the period `2 pi r`) or not
    /// (`None`: the whole cylinder). On the axis the foot is at the domain's start in `u`.
    #[must_use]
    pub fn invert(&self, p: Point3, domain: Option<&Extent2d>) -> Inversion<Point2> {
        let periods = Periods {
            u: Some(self.period()),
            v: None,
        };
        invert::invert(self.closest(p), periods, domain, |uv| {
            invert::foot(p, uv, self.point(uv))
        })
    }
}
