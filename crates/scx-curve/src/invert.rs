// Derived from solidcore `solidcore/crates/solidcore/src/curve/line.rs`,
// `solidcore/crates/solidcore/src/curve/ellipse/p2.rs` and
// `solidcore/crates/solidcore/src/geom/geom_utility/p1.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from those files): Upstream: `source/SMLib/src/SmLine.cpp`,
// `source/SMLib/inc/SmLine.h`. Upstream: `source/SMLib/src/SmEllipse.cpp`,
// `source/SMLib/inc/SmEllipse.h`. Upstream: `source/SMLib/src/SmGeomUtility.cpp`,
// `source/SMLib/inc/SmGeomUtility.h`.
// Changes: one closest-point routine per kind and one inversion against a domain, as values
// (63 X8, D7): `Closest` and 57 F6's `Inversion { Inside, Outside }` of a `Foot`, with no
// `Failed`, status number or out-parameter. The line keeps `line_closest_point`'s projection
// `t = (p - o).d / d.d`; a degenerate line cannot be built (CU1), so its `t = 0` fallback is
// gone. The circle keeps `drop_point_fast`'s angle and its axis lesson (no unique angle
// there), now exact: only a query on the axis itself has every point nearest, where the pin
// used a band of `SM_EFF_ZERO` scaled by the model and returned the domain's two ends. The
// ellipse's `step_inversion` (`atan2(rx/ry dy, dx)`) is the foot only of points on the curve;
// here the true foot is solved in the first quadrant (one stationary point there: the
// evolute's double roots lie in the other quadrants), from `scx-algo`'s quartic in
// `tan(t/2)` polished by a bracketed Newton on the angle. The axis queries inside the evolute
// (two symmetric feet) and the centre are closed forms. Angles are radians (63 X11); the
// seam and the domain's ends are read from `at` against the domain, not classified.

//! The nearest point of a curve to a point, and its inversion against a domain (63 §3.2).
//!
//! - [`Line::closest`] is one [`Foot`]: the projection onto the line.
//! - The conics' `closest` is a [`Closest`]: one foot, two equally near (a query on an
//!   ellipse's axis inside its evolute, or at its centre), or every point (a circle's axis).
//! - `invert(p, domain)` picks one foot and says whether it lies [`Inversion::Inside`] the
//!   domain, or [`Inversion::Outside`]; `None` is the kind's own domain. The foot is the
//!   kind's nearest point either way: an outside foot is not moved to the domain's end.
//! - [`Curve::invert`] and [`Curve2::invert`] dispatch. A degree-1 NURBS curve's
//!   inversion is a closed form; a higher degree's is a search under a budget
//!   ([`Curve::invert_within`]), so [`Curve::invert`] refuses it as
//!   [`Unsupported`](crate::CurveError::Unsupported), as does [`Curve2::invert`] for any
//!   2-D NURBS curve. A curve on a chart's is a certified search under a budget
//!   ([`crate::chart_invert`]).
//!
//! Every analytic arm is a closed form or a bounded polish (at most [`POLISH_STEPS`]
//! Newton or bisection steps), so it takes no budget and cannot fail. A non-finite query
//! gives a foot with NaN parts, as evaluation does.

use scx_algo::polynomial::solve_quartic;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{self, acos, asin, atan, atan2, sin_cos};
pub use scx_num::invert::{Foot, Inversion};
use scx_num::math::{EFF_ZERO, HALF_PI, PI, TWO_PI};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};

use crate::conic::{Circle, Circle2, Ellipse, Ellipse2};
use crate::curve::{Curve, Curve2};
use crate::error::{CurveError, Unsupported};
use crate::line::{Line, Line2};
use crate::open_conic::{Hyperbola, Hyperbola2, Parabola, Parabola2};

/// The most steps the ellipse's polish takes. Bisection alone closes the quarter turn's
/// bracket to below an ulp of the angle in under 60.
pub const POLISH_STEPS: u32 = 64;

/// The steps the cheap seed's polish may take before the quartic seeds it instead.
const FAST_STEPS: u32 = 6;

/// Every nearest point of a curve to a query.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Closest<A = f64, Q = Point3> {
    /// One nearest point.
    One(Foot<A, Q>),
    /// Two, equally near, in increasing `at` within the kind's period.
    Two([Foot<A, Q>; 2]),
    /// Every point of the curve is at `distance`: a query on a circle's axis, or at the
    /// centre of an ellipse with equal semi-axes.
    Every {
        /// The common distance.
        distance: f64,
    },
}

// ---------------------------------------------------------------- the kinds

impl Line {
    /// The nearest point to `p`: the projection `t = (p - o).d / d.d`.
    #[must_use]
    pub fn closest(&self, p: Point3) -> Foot {
        let d = self.direction();
        let at = (p - self.origin()).dot(d) / d.dot(d);
        foot3(p, at, self.point(at))
    }

    /// The nearest point to `p`, inside `domain` or not (`None`: every `t`).
    #[must_use]
    pub fn invert(&self, p: Point3, domain: Option<&Extent1d>) -> Inversion {
        place(self.closest(p), domain)
    }
}

impl Line2 {
    /// The nearest point to `p`: the projection `t = (p - o).d / d.d`.
    #[must_use]
    pub fn closest(&self, p: Point2) -> Foot<f64, Point2> {
        let d = self.direction();
        let at = (p - self.origin()).dot(d) / d.dot(d);
        foot2(p, at, self.point(at))
    }

    /// The nearest point to `p`, inside `domain` or not (`None`: every `t`).
    #[must_use]
    pub fn invert(&self, p: Point2, domain: Option<&Extent1d>) -> Inversion<f64, Point2> {
        place(self.closest(p), domain)
    }
}

impl Circle {
    /// Sufficient evidence that the ray from the centre through `p`
    /// lies in the circle plane and meets the open arc of `domain`.
    /// The same foot must be accepted by the numerical inversion.
    ///
    /// Only signed coordinate frames and the principal angle or an
    /// adjacent turn are tested. A false result is inconclusive, including
    /// at the centre, the angle cut and an uncertain endpoint.
    #[must_use]
    pub fn covers_radial_foot(&self, p: Point3, domain: &Extent1d) -> bool {
        use scx_num::frame::Sense;
        use scx_num::{interval::Ivl, trig::Trig};
        let Some(v) = self.frame().signed_axis_offsets(p) else {
            return false;
        };
        if v.z != Ivl::from(0.) {
            return false;
        }
        let x = v.x;
        let y = match self.sense() {
            Sense::Forward => v.y,
            Sense::Reversed => Ivl::new(-v.y.hi, -v.y.lo),
        };
        let angle = Ivl::atan2(y, x);
        if !angle.is_finite() || angle.hi - angle.lo >= PI {
            return false;
        }
        let Inversion::Inside(foot) = self.invert(p, Some(domain)) else {
            return false;
        };
        let turn = Ivl::new(TWO_PI.next_down(), TWO_PI.next_up());
        [angle, angle.add_ulp(turn), angle.sub_ulp(turn)]
            .into_iter()
            .any(|a| {
                domain.min() < a.lo && a.hi < domain.max() && a.lo <= foot.at && foot.at <= a.hi
            })
    }

    /// Whether the ray from the centre through `p` meets the circle at
    /// parameter zero, an endpoint of `domain`. The frame must be an
    /// exact signed coordinate frame and inversion must return that same
    /// endpoint. A false answer is inconclusive. A caller using a stored
    /// topological vertex must also check it agrees with the curve.
    #[must_use]
    pub fn radial_endpoint_at_zero(&self, p: Point3, domain: &Extent1d) -> bool {
        use scx_num::interval::Ivl;
        if domain.min() != 0. && domain.max() != 0. {
            return false;
        }
        let Some(v) = self.frame().signed_axis_offsets(p) else {
            return false;
        };
        v.x.lo > 0.
            && v.y == Ivl::from(0.)
            && v.z == Ivl::from(0.)
            && matches!(self.invert(p, Some(domain)), Inversion::Inside(f) if f.at == 0. && f.point == self.point(0.))
    }

    /// The nearest points to `p`: one, at the angle of `p`'s projection into the plane, or
    /// every point for `p` on the axis.
    #[must_use]
    pub fn closest(&self, p: Point3) -> Closest {
        let (u, v) = local3(
            self.frame().origin(),
            self.frame().x().as_vec(),
            self.y3(),
            p,
        );
        conic_feet(circle_angles(u, v), |t| foot3(p, t, self.point(t)))
    }

    /// The nearest point to `p`, inside `domain` (an angle range, wrapped by the period)
    /// or not (`None`: the whole turn). On the axis the foot is at the domain's start.
    #[must_use]
    pub fn invert(&self, p: Point3, domain: Option<&Extent1d>) -> Inversion {
        invert_periodic(self.closest(p), domain, |t| foot3(p, t, self.point(t)))
    }

    fn y3(&self) -> Vec3 {
        self.frame().y().as_vec() * self.sense().sign()
    }
}

impl Circle2 {
    /// The nearest points to `p`: one, at `p`'s angle about the centre, or every point for
    /// `p` at the centre.
    #[must_use]
    pub fn closest(&self, p: Point2) -> Closest<f64, Point2> {
        let (u, v) = local2(
            self.frame().origin(),
            self.frame().x().as_vec(),
            self.y2(),
            p,
        );
        conic_feet(circle_angles(u, v), |t| foot2(p, t, self.point(t)))
    }

    /// The nearest point to `p`, inside `domain` or not; see [`Circle::invert`].
    #[must_use]
    pub fn invert(&self, p: Point2, domain: Option<&Extent1d>) -> Inversion<f64, Point2> {
        invert_periodic(self.closest(p), domain, |t| foot2(p, t, self.point(t)))
    }

    fn y2(&self) -> Vec2 {
        self.frame().y().as_vec() * self.sense().sign()
    }
}

impl Ellipse {
    /// The nearest points to `p`: one, or two symmetric ones for `p` at the centre or on
    /// the major axis inside the evolute (`|u| < (a^2 - b^2) / a`), or every point at the
    /// centre of an ellipse with equal semi-axes. Measured in the plane: `p`'s offset along
    /// the frame's z changes the distance, not the feet.
    #[must_use]
    pub fn closest(&self, p: Point3) -> Closest {
        let (u, v) = local3(
            self.frame().origin(),
            self.frame().x().as_vec(),
            self.y3(),
            p,
        );
        let angles = ellipse_angles(self.semi_x().mm(), self.semi_y().mm(), u, v);
        conic_feet(angles, |t| foot3(p, t, self.point(t)))
    }

    /// The nearest point to `p`, inside `domain` or not; see [`Circle::invert`]. Of two
    /// equally near feet, the first inside the domain, else the first.
    #[must_use]
    pub fn invert(&self, p: Point3, domain: Option<&Extent1d>) -> Inversion {
        invert_periodic(self.closest(p), domain, |t| foot3(p, t, self.point(t)))
    }

    fn y3(&self) -> Vec3 {
        self.frame().y().as_vec() * self.sense().sign()
    }

    /// The possible second local minimum, when neither of the whole ellipse's
    /// nearest feet belongs to the arc. Work in major, minor order and reflect
    /// the query into the first quadrant. The foot on the other side of the
    /// major axis then has coordinates (a cos s, -b sin s).
    fn second_minimum(&self, p: Point3, domain: &Extent1d) -> Option<Foot> {
        let (u, v) = local3(
            self.frame().origin(),
            self.frame().x().as_vec(),
            self.y3(),
            p,
        );
        let (a, b) = (self.semi_x().mm(), self.semi_y().mm());
        let swap = a < b;
        let (a, b, u, v) = if swap { (b, a, v, u) } else { (a, b, u, v) };
        // A query on the major axis already had both tied minima considered.
        if a == b || v == 0.0 {
            return None;
        }
        let scale = 1.0 / pow2_floor(a);
        let (a, b) = (a * scale, b * scale);
        let (d, x, y) = (
            (a - b) * (a + b),
            a * (u.abs() * scale),
            b * (v.abs() * scale),
        );
        if x >= d || y >= d {
            return None;
        }
        // On the lower half the derivative of half the squared distance
        // divided by sin s is h = x - d cos s + y cot s. Its slope has
        // the sign of d sin³ s - y. Thus only its increasing middle part
        // can contain a minimum. h(pi/2) = x >= 0, so its first half
        // suffices. On the upper half the corresponding sign is always
        // positive, giving just the whole ellipse's nearest foot.
        let lo = asin(fmath::cbrt(y / d));
        let g = |s: f64| {
            let (sn, cs) = sin_cos(s);
            let value = (x - d * cs) * sn + y * cs;
            let slope = (x - d * cs) * cs + (d * sn - y) * sn;
            (value, slope, 0.0)
        };
        if g(lo).0 >= 0.0 {
            return None;
        }
        let s = if x == 0.0 {
            HALF_PI
        } else {
            polish(&g, acos(x / d), (lo, HALF_PI), POLISH_STEPS, false).0
        };
        let (sn, cs) = sin_cos(s);
        let (major, minor) = (cs.copysign(u), -sn.copysign(v));
        let (cos, sin) = if swap { (minor, major) } else { (major, minor) };
        // The turn from the arc's start to the foot, from their sines and cosines: only this
        // small angle is wrapped, so an arc many turns out keeps the foot's phase. One
        // rounding is left, of the sum. It is monotone, so a foot before the arc's end is
        // not put past it, and one rounded onto an end is that end, which the caller has.
        let (sin0, cos0) = sin_cos(domain.min());
        let on = atan2(cos0 * sin - sin0 * cos, cos0 * cos + sin0 * sin);
        let at = domain.min() + if on < 0.0 { on + TWO_PI } else { on };
        (domain.min() < at && at < domain.max()).then(|| foot3(p, at, self.point(at)))
    }
}

impl Ellipse2 {
    /// The nearest points to `p`; see [`Ellipse::closest`].
    #[must_use]
    pub fn closest(&self, p: Point2) -> Closest<f64, Point2> {
        let (u, v) = local2(
            self.frame().origin(),
            self.frame().x().as_vec(),
            self.y2(),
            p,
        );
        let angles = ellipse_angles(self.semi_x().mm(), self.semi_y().mm(), u, v);
        conic_feet(angles, |t| foot2(p, t, self.point(t)))
    }

    /// The nearest point to `p`, inside `domain` or not; see [`Ellipse::invert`].
    #[must_use]
    pub fn invert(&self, p: Point2, domain: Option<&Extent1d>) -> Inversion<f64, Point2> {
        invert_periodic(self.closest(p), domain, |t| foot2(p, t, self.point(t)))
    }

    fn y2(&self) -> Vec2 {
        self.frame().y().as_vec() * self.sense().sign()
    }
}

macro_rules! open_conic {
    ($ty:ident, $p:ident, $local:ident, $foot:ident, $doc:literal) => {
        impl $ty {
            #[doc = $doc]
            #[must_use]
            pub fn closest(&self, p: $p) -> Closest<f64, $p> {
                match self.params(p) {
                    Params::One(t) => Closest::One($foot(p, t, self.point(t))),
                    Params::Two(s, t) => {
                        Closest::Two([$foot(p, s, self.point(s)), $foot(p, t, self.point(t))])
                    }
                }
            }

            /// The nearest point to `p`, inside `domain` or not (`None`: every `t`). Of two
            /// equally near feet, the first inside the domain, else the first. An outside
            /// foot is reported as it is, not moved to the domain's end (CU4).
            #[must_use]
            pub fn invert(&self, p: $p, domain: Option<&Extent1d>) -> Inversion<f64, $p> {
                let at = |t: f64| place($foot(p, t, self.point(t)), domain);
                match self.params(p) {
                    Params::One(t) => at(t),
                    Params::Two(s, t) => {
                        let (f, g) = (at(s), at(t));
                        if f.is_inside() || !g.is_inside() {
                            f
                        } else {
                            g
                        }
                    }
                }
            }

            fn params(&self, p: $p) -> Params {
                let y = self.frame().y().as_vec() * self.sense().sign();
                let (u, v) = $local(self.frame().origin(), self.frame().x().as_vec(), y, p);
                self.feet(u, v)
            }
        }
    };
}

open_conic!(
    Parabola,
    Point3,
    local3,
    foot3,
    "The nearest points to `p`: one, or two mirrored ones for `p` on the axis beyond the \
     evolute's cusp (`u > 2 F`, the cusp at `vertex + 2 F x`). Measured in the plane: `p`'s \
     offset along the frame's z changes the distance, not the feet."
);
open_conic!(
    Parabola2,
    Point2,
    local2,
    foot2,
    "The nearest points to `p`; see [`Parabola::closest`]."
);
open_conic!(
    Hyperbola,
    Point3,
    local3,
    foot3,
    "The nearest points to `p`: one, or two mirrored ones for `p` on the axis beyond the \
     evolute's cusp (`u > (a^2 + b^2) / a`). Measured in the plane, as \
     [`Parabola::closest`]."
);
open_conic!(
    Hyperbola2,
    Point2,
    local2,
    foot2,
    "The nearest points to `p`; see [`Hyperbola::closest`]."
);

impl Parabola {
    fn feet(&self, u: f64, v: f64) -> Params {
        parabola_params(self.focal().mm(), u, v)
    }
}

impl Parabola2 {
    fn feet(&self, u: f64, v: f64) -> Params {
        parabola_params(self.focal().mm(), u, v)
    }
}

impl Hyperbola {
    fn feet(&self, u: f64, v: f64) -> Params {
        hyperbola_params(self.semi_x().mm(), self.semi_y().mm(), u, v)
    }
}

impl Hyperbola2 {
    fn feet(&self, u: f64, v: f64) -> Params {
        hyperbola_params(self.semi_x().mm(), self.semi_y().mm(), u, v)
    }
}

// ---------------------------------------------------------------- the enums

impl Curve {
    /// The nearest points to `p`; see each kind's `closest`. A line's foot is
    /// [`Closest::One`].
    ///
    /// # Errors
    ///
    /// [`Unsupported::NurbsInversion`] for a NURBS curve.
    #[inline]
    pub fn closest(&self, p: Point3) -> Result<Closest, CurveError> {
        match self {
            Self::Line(c) => Ok(Closest::One(c.closest(p))),
            Self::Circle(c) => Ok(c.closest(p)),
            Self::Ellipse(c) => Ok(c.closest(p)),
            Self::Parabola(c) => Ok(c.closest(p)),
            Self::Hyperbola(c) => Ok(c.closest(p)),
            Self::Nurbs(_) => Err(CurveError::Unsupported(Unsupported::NurbsInversion)),
        }
    }

    /// The nearest point to `p`, inside `domain` or not (`None`: the kind's own domain);
    /// see each kind's `invert`. A degree-1 NURBS curve (a polyline, rational or not) is
    /// answered in closed form, span by span, as [`Curve::invert_within`] answers it: the
    /// nearest point inside `domain` when `domain` meets the curve's own (then
    /// [`Inversion::Inside`]), else of the whole curve and [`Inversion::Outside`].
    ///
    /// # Errors
    ///
    /// [`Unsupported::NurbsInversion`] for a NURBS curve of degree 2 or more: its inversion
    /// is a search under a budget, [`Curve::invert_within`].
    #[inline]
    pub fn invert(&self, p: Point3, domain: Option<&Extent1d>) -> Result<Inversion, CurveError> {
        match self {
            Self::Line(c) => Ok(c.invert(p, domain)),
            Self::Circle(c) => Ok(c.invert(p, domain)),
            Self::Ellipse(c) => Ok(c.invert(p, domain)),
            Self::Parabola(c) => Ok(c.invert(p, domain)),
            Self::Hyperbola(c) => Ok(c.invert(p, domain)),
            Self::Nurbs(n) => crate::nurbs_invert::invert_linear(n, p, domain, &mut || Ok(())),
        }
    }
}

impl Curve {
    /// [`Curve::invert`] for every kind, a NURBS curve's of degree 2 or more by a certified
    /// search over its Bezier pieces (research 77 RY4) charged to `budget` and polled against `stop`: the nearest
    /// point of the curve inside `domain` when `domain` meets the curve's own (then the foot
    /// is [`Inversion::Inside`]), else of the whole curve and [`Inversion::Outside`]. The
    /// foot's distance is the least over that range to a gap of `1e-12` of its size, no less
    /// than a few dozen ulps of the largest coordinate, and a tie (a circle queried at its
    /// centre) gives any one of the tied feet. A NURBS curve of degree 1 is read segment by segment,
    /// each 64 past the first 64 a unit of `budget` and a look at `stop`; where it has weights they
    /// are read first, one more than the segments, and cost the same again: 64 segments with weights
    /// take one unit, 65 take two. The analytic kinds take neither and answer as [`Curve::invert`].
    ///
    /// # Errors
    ///
    /// [`CurveError::Exhausted`] when `budget` runs out and [`CurveError::Stopped`] when `stop`
    /// is set (neither leaves a partial foot); [`Unsupported::NurbsInversion`] for a NURBS
    /// curve with a weight that is not positive.
    pub fn invert_within(
        &self,
        p: Point3,
        domain: Option<&Extent1d>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Inversion, CurveError> {
        match self {
            Self::Nurbs(n) => crate::nurbs_invert::invert(n, p, domain, budget, stop),
            other => other.invert(p, domain),
        }
    }

    /// Whether the nearest point of the curve to `p` lies inside `domain` and within `d` of `p`: as
    /// [`Curve::invert_within`]'s foot tells it, but for a distance within that foot's gap of `d`.
    ///
    /// perf: on a NURBS curve the search stops at the first point as near and passes by all that is
    /// farther, so that it polishes no foot.
    ///
    /// # Errors
    ///
    /// As [`Curve::invert_within`].
    pub fn comes_within(
        &self,
        p: Point3,
        domain: &Extent1d,
        d: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CurveError> {
        match self {
            Self::Nurbs(n) => crate::nurbs_invert::comes_within(n, p, domain, d, budget, stop),
            other => Ok(
                matches!(other.invert(p, Some(domain))?, Inversion::Inside(f) if f.distance <= d),
            ),
        }
    }

    /// A point of the curve over `domain` near `p`, its parameter, found by a local or bounded calculation:
    /// on a NURBS curve by Newton from `start` alone (a local nearest only, or no nearest
    /// where Newton stops early), on a line, circle or ellipse the nearest point over `domain`
    /// ([`Curve::invert`] and [`Curve::foot_within`]). `None` where Newton finds no point.
    ///
    /// For a parabola or hyperbola the nearer end is only an upper bound when
    /// the unrestricted foot is outside the interval. An ellipse can require
    /// a second bounded projection, charged by [`Curve::foot_within_metered`].
    ///
    /// Any point of the curve bounds the nearest distance above, so a caller that wants an
    /// upper bound (a contact search's witness) needs no certified foot.
    ///
    /// # Errors
    ///
    /// [`CurveError::Exhausted`] when `budget` runs out and [`CurveError::Stopped`] when
    /// `stop` is set; an analytic kind's [`Curve::invert`] errors.
    pub fn point_near(
        &self,
        p: Point3,
        domain: &Extent1d,
        start: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, CurveError> {
        match self {
            Self::Nurbs(n) if n.degree() > 1 => {
                crate::nurbs_invert::local_foot(n, p, domain, start, budget, stop)
            }
            other => {
                let inv = other.invert(p, Some(domain))?;
                Ok(Some(
                    other.foot_within_metered(domain, p, inv, budget, stop)?.at,
                ))
            }
        }
    }

    /// The foot of `p` on the piece of this curve over `domain`, from `inversion`, its
    /// inversion over that domain ([`Curve::invert_within`]): an [`Inversion::Inside`] foot
    /// as it is; an [`Inversion::Outside`] one (an analytic kind's nearest point is its own,
    /// past the piece's ends or a turn round) is replaced by the nearer of the piece's two
    /// ends, unless an ellipse's second local minimum on the arc is nearer.
    /// This gives the nearest point for lines, circles and ellipses. On an open
    /// conic an end gives only an upper bound (row `PF1492`).
    ///
    /// Nearest is to rounding, and the parameter is rounded too. At an ellipse's second minimum and
    /// at an end the point and the distance are the curve's at the `f64` returned: an arc `2^k`
    /// turns out has steps of about `2^(k - 50)` radians, so its foot can be off by half a step along
    /// the curve, and the distance is that of the point there, not the least over the real numbers
    /// between. An inside foot is the inversion's own, passed on as it is: far out on a periodic
    /// curve its parameter may have been wrapped into `domain` after its distance was taken, so
    /// the point at the parameter can lie farther than the distance says (row `PF9747`).
    ///
    /// The extra ellipse projection has a fixed iteration bound. This
    /// unmetered entry point neither charges work nor polls a stop flag.
    /// [`Curve::foot_within_metered`] charges one unit and checks for a
    /// stop before that projection.
    #[must_use]
    pub fn foot_within(&self, domain: &Extent1d, p: Point3, inversion: Inversion) -> Foot {
        match inversion {
            Inversion::Inside(f) => f,
            Inversion::Outside(_) => {
                let end = |at: f64| {
                    let point = self.point(at);
                    Foot {
                        at,
                        point,
                        distance: (point - p).length(),
                    }
                };
                let (a, b) = (end(domain.min()), end(domain.max()));
                let best = if b.distance < a.distance { b } else { a };
                if let Self::Ellipse(e) = self
                    && let Some(f) = e.second_minimum(p, domain)
                    && f.distance < best.distance
                {
                    return f;
                }
                best
            }
        }
    }

    /// [`Curve::foot_within`] with one extra unit for the bounded second
    /// projection when the whole ellipse's nearest foot is outside the arc.
    /// The caller accounts for the original inversion.
    ///
    /// # Errors
    ///
    /// Stopped or exhausted before the second projection.
    pub fn foot_within_metered(
        &self,
        domain: &Extent1d,
        p: Point3,
        inversion: Inversion,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Foot, CurveError> {
        if !inversion.is_inside() && matches!(self, Self::Ellipse(_)) {
            stop.check()?;
            budget.charge(1)?;
        }
        Ok(self.foot_within(domain, p, inversion))
    }
}

impl Curve2 {
    /// The nearest points to `p`; see [`Curve::closest`]. Only a curve on a chart searches
    /// ([`OnChart::closest`](crate::OnChart::closest)), under `budget` and `stop`; the
    /// analytic kinds take neither.
    ///
    /// # Errors
    ///
    /// [`Unsupported::NurbsInversion`] for a NURBS curve,
    /// [`Unsupported::AngleLineInversion`] for an angle line,
    /// [`Unsupported::AngleWaveInversion`] for an angle wave,
    /// [`Unsupported::BoostLineInversion`] for a boost line with a rate or a `p` past its
    /// reach (one of no rate is a closed form);
    /// [`CurveError::Exhausted`] or [`CurveError::Stopped`] for a curve on a chart.
    #[inline]
    pub fn closest(
        &self,
        p: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Closest<f64, Point2>, CurveError> {
        match self {
            Self::Line(c) => Ok(Closest::One(c.closest(p))),
            Self::Circle(c) => Ok(c.closest(p)),
            Self::Ellipse(c) => Ok(c.closest(p)),
            Self::Parabola(c) => Ok(c.closest(p)),
            Self::Hyperbola(c) => Ok(c.closest(p)),
            Self::Nurbs(_) => Err(CurveError::Unsupported(Unsupported::NurbsInversion)),
            Self::AngleLine(_) => Err(CurveError::Unsupported(Unsupported::AngleLineInversion)),
            Self::AngleWave(_) => Err(CurveError::Unsupported(Unsupported::AngleWaveInversion)),
            Self::BoostLine(c) => c.closest(p),
            Self::OnChart(c) => Ok(Closest::One(c.closest(p, budget, stop)?)),
        }
    }

    /// The nearest point to `p`, inside `domain` or not; see [`Curve::invert`] and
    /// [`Curve2::closest`].
    ///
    /// # Errors
    ///
    /// As [`Curve2::closest`].
    #[inline]
    pub fn invert(
        &self,
        p: Point2,
        domain: Option<&Extent1d>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Inversion<f64, Point2>, CurveError> {
        match self {
            Self::Line(c) => Ok(c.invert(p, domain)),
            Self::Circle(c) => Ok(c.invert(p, domain)),
            Self::Ellipse(c) => Ok(c.invert(p, domain)),
            Self::Parabola(c) => Ok(c.invert(p, domain)),
            Self::Hyperbola(c) => Ok(c.invert(p, domain)),
            Self::Nurbs(_) => Err(CurveError::Unsupported(Unsupported::NurbsInversion)),
            Self::AngleLine(_) => Err(CurveError::Unsupported(Unsupported::AngleLineInversion)),
            Self::AngleWave(_) => Err(CurveError::Unsupported(Unsupported::AngleWaveInversion)),
            Self::BoostLine(c) => match c.closest(p)? {
                Closest::One(f) => Ok(place(f, domain)),
                _ => Err(CurveError::Unsupported(Unsupported::BoostLineInversion)),
            },
            Self::OnChart(c) => c.invert(p, domain, budget, stop),
        }
    }
}

// ---------------------------------------------------------------- shared

fn foot3(p: Point3, at: f64, point: Point3) -> Foot {
    Foot {
        at,
        point,
        distance: (p - point).length(),
    }
}

fn foot2(p: Point2, at: f64, point: Point2) -> Foot<f64, Point2> {
    Foot {
        at,
        point,
        distance: (p - point).length(),
    }
}

/// `p`'s coordinates along the conic's x and signed y (the direction its angle turns).
fn local3(o: Point3, x: Vec3, y: Vec3, p: Point3) -> (f64, f64) {
    let d = p - o;
    (d.dot(x), d.dot(y))
}

fn local2(o: Point2, x: Vec2, y: Vec2, p: Point2) -> (f64, f64) {
    let d = p - o;
    (d.dot(x), d.dot(y))
}

/// A conic's nearest angles, each in `[0, 2 pi)`.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Angles {
    One(f64),
    Two(f64, f64),
    Every,
}

/// The feet at the angles (`foot` builds one at a parameter); [`Angles::Every`]'s distance
/// is the foot's at angle 0.
fn conic_feet<Q>(angles: Angles, foot: impl Fn(f64) -> Foot<f64, Q>) -> Closest<f64, Q> {
    match angles {
        Angles::One(t) => Closest::One(foot(t)),
        Angles::Two(s, t) => Closest::Two([foot(s), foot(t)]),
        Angles::Every => Closest::Every {
            distance: foot(0.0).distance,
        },
    }
}

/// An angle from `atan2` (in `[-pi, pi]`) into `[0, 2 pi)`; `-0` becomes `0`.
fn turn(t: f64) -> f64 {
    if t < 0.0 {
        let w = t + TWO_PI;
        if w < TWO_PI { w } else { 0.0 }
    } else {
        t + 0.0
    }
}

/// The circle's angle of `(u, v)`; every angle only at the centre itself (zero is zero).
fn circle_angles(u: f64, v: f64) -> Angles {
    if u == 0.0 && v == 0.0 {
        Angles::Every
    } else {
        Angles::One(turn(atan2(v, u)))
    }
}

/// The ellipse `(a cos t, b sin t)`'s nearest angles to `(u, v)`, `a, b > 0`.
fn ellipse_angles(a: f64, b: f64, u: f64, v: f64) -> Angles {
    if !(u.is_finite() && v.is_finite()) {
        return Angles::One(f64::NAN);
    }
    // Scale by a power of two (exact) so the larger semi-axis is in [1, 2).
    let e = 1.0 / pow2_floor(a.max(b));
    let (a, b, uu, vv) = (a * e, b * e, (u * e).abs(), (v * e).abs());
    if uu == 0.0 && vv == 0.0 {
        return if a > b {
            Angles::Two(HALF_PI, 3.0 * HALF_PI)
        } else if a < b {
            Angles::Two(0.0, PI)
        } else {
            Angles::Every
        };
    }
    // The quadrant of (u, v) maps a first-quadrant angle `s` to the answer.
    let map = |s: f64| -> f64 {
        match (u < 0.0, v < 0.0) {
            (false, false) => s + 0.0,
            (true, false) => PI - s,
            (true, true) => PI + s,
            (false, true) => {
                let w = TWO_PI - s;
                if w < TWO_PI { w } else { 0.0 }
            }
        }
    };
    if vv == 0.0 {
        // On the x axis: two feet inside the evolute's span of the major axis.
        if a > b {
            let c = a * uu / ((a - b) * (a + b));
            if c < 1.0 {
                let s = acos(c);
                return sorted(map(s), map(-s));
            }
        }
        return Angles::One(map(0.0));
    }
    if uu == 0.0 {
        if b > a {
            let c = b * vv / ((b - a) * (b + a));
            if c < 1.0 {
                let s = asin(c);
                return sorted(map(s), map(PI - s));
            }
        }
        return Angles::One(map(HALF_PI));
    }
    Angles::One(map(quadrant_root(a, b, uu, vv)))
}

fn sorted(s: f64, t: f64) -> Angles {
    let (s, t) = (turn_wrap(s), turn_wrap(t));
    if s <= t {
        Angles::Two(s, t)
    } else {
        Angles::Two(t, s)
    }
}

/// Any angle within one turn of `[0, 2 pi)` into it.
fn turn_wrap(t: f64) -> f64 {
    if t < 0.0 {
        turn(t)
    } else if t >= TWO_PI {
        t - TWO_PI
    } else {
        t + 0.0
    }
}

/// The largest power of two not above `x` (`x` positive and finite).
fn pow2_floor(x: f64) -> f64 {
    f64::from_bits(x.to_bits() & 0xfff0_0000_0000_0000).max(f64::MIN_POSITIVE)
}

/// The one root in `(0, pi/2)` of `g(s) = k sin s cos s + a u sin s - b v cos s`,
/// `k = b^2 - a^2`, for `u, v > 0`: the first-quadrant stationary point of the distance
/// from `(u, v)` to `(a cos s, b sin s)`, which is the nearest. `g(0) = -b v < 0` and
/// `g(pi/2) = a u > 0` bracket it.
fn quadrant_root(a: f64, b: f64, u: f64, v: f64) -> f64 {
    let k = (b - a) * (b + a);
    let (au, bv) = (a * u, b * v);
    let g = |s: f64| -> (f64, f64, f64) {
        let (sn, cs) = sin_cos(s);
        let val = k * sn * cs + au * sn - bv * cs;
        let der = k * (cs - sn) * (cs + sn) + au * cs + bv * sn;
        let noise = (k * sn * cs).abs() + au * sn + bv * cs;
        (val, der, noise)
    };
    // The cheap seed is the foot of a point on the curve, atan2(a v, b u). Near the curve the
    // polish closes in a few steps; one that does not converge within `FAST_STEPS` is redone
    // from the quartic's seed. The root is unique in the quadrant and the bracket keeps every
    // step inside it, so either seed ends at the root. The fast polish also stops where `g`
    // is within rounding of zero (4 eps of its terms' size) and the Newton step is within 4
    // eps of `s`; the quartic's polish keeps the exact stop.
    let cheap = atan2(a * v, b * u);
    if cheap > 0.0 && cheap < HALF_PI {
        let (s, done) = polish(&g, cheap, (0.0, HALF_PI), FAST_STEPS, true);
        if done {
            return s;
        }
    }
    // The seed: with w = tan(s/2), g (1 + w^2)^2 is the quartic
    // b v w^4 + 2 (a u - k) w^3 + 2 (a u + k) w - b v.
    let c = [-bv, 2.0 * (au + k), 0.0, 2.0 * (au - k), bv];
    let m = c.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let c = c.map(|x| x / m);
    let mut best = (f64::INFINITY, HALF_PI * 0.5);
    for &w in solve_quartic(&c, EFF_ZERO).iter() {
        if (0.0..=1.0).contains(&w) {
            let s = 2.0 * atan(w);
            let r = g(s).0.abs();
            if r < best.0 {
                best = (r, s);
            }
        }
    }
    polish(&g, best.1, (0.0, HALF_PI), POLISH_STEPS, false).0
}

/// Newton steps on `g` (its value, slope and the size of its terms) from `s0`, safeguarded by
/// bisection inside the bracket `(lo, hi)` (`g` below zero at `lo`, above at `hi`, one root
/// between); and whether it converged within `steps`. `fast` adds the rounding-level stop.
fn polish(
    g: &impl Fn(f64) -> (f64, f64, f64),
    s0: f64,
    (mut lo, mut hi): (f64, f64),
    steps: u32,
    fast: bool,
) -> (f64, bool) {
    let mut s = s0;
    for _ in 0..steps {
        let (val, der, noise) = g(s);
        if val == 0.0 {
            return (s, true);
        }
        if val < 0.0 {
            lo = s;
        } else {
            hi = s;
        }
        let newton = s - val / der;
        if fast
            && val.abs() <= 4.0 * f64::EPSILON * noise
            && (newton - s).abs() <= 4.0 * f64::EPSILON * s.abs()
        {
            return (s, true);
        }
        let next = if newton > lo && newton < hi {
            newton
        } else {
            0.5 * (lo + hi)
        };
        if next == s || (next - s).abs() <= f64::EPSILON * s.abs() {
            return (next, true);
        }
        s = next;
    }
    (s, false)
}

/// Picks one of `closest`'s feet and places it against a periodic `domain` (`at` wrapped by
/// whole turns to start at the domain's `min`); `foot` builds the foot at the domain's
/// start for [`Closest::Every`].
fn invert_periodic<Q>(
    closest: Closest<f64, Q>,
    domain: Option<&Extent1d>,
    foot: impl Fn(f64) -> Foot<f64, Q>,
) -> Inversion<f64, Q> {
    let wrap = |f: Foot<f64, Q>| -> Foot<f64, Q> {
        match domain {
            Some(e) if f.at.is_finite() => Foot {
                at: e.min() + (f.at - e.min()).rem_euclid(TWO_PI),
                ..f
            },
            _ => f,
        }
    };
    match closest {
        Closest::One(f) => place_periodic(wrap(f), domain),
        Closest::Two([f, g]) => {
            let (f, g) = (
                place_periodic(wrap(f), domain),
                place_periodic(wrap(g), domain),
            );
            if f.is_inside() || !g.is_inside() {
                f
            } else {
                g
            }
        }
        Closest::Every { .. } => Inversion::Inside(foot(domain.map_or(0.0, Extent1d::min))),
    }
}

/// A periodic foot already wrapped to the domain: inside when `at <= max` or the domain
/// spans a whole turn.
fn place_periodic<Q>(f: Foot<f64, Q>, domain: Option<&Extent1d>) -> Inversion<f64, Q> {
    let inside = match domain {
        _ if f.at.is_nan() => false,
        None => true,
        Some(e) => e.length() >= TWO_PI || (e.min() <= f.at && f.at <= e.max()),
    };
    if inside {
        Inversion::Inside(f)
    } else {
        Inversion::Outside(f)
    }
}

/// An open conic's nearest parameters, increasing.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Params {
    One(f64),
    Two(f64, f64),
}

/// The parabola `(F s^2, 2 F s)`'s nearest parameters to `(u, v)`, `F > 0`.
///
/// The distance is stationary where `g(s) = F s^3 + (2 F - u) s - v` is zero. For `v > 0`
/// the nearest root is the one positive one (a negative `s` is farther than `-s`, and `g` is
/// convex on `s > 0` with `g(0) = -v`); it is below `hi = max(sqrt(2 (u - 2 F)+ / F),
/// cbrt(2 v / F))`, where `g >= 0`. Cardano's root (stable forms: no difference of like
/// terms) seeds a bracketed Newton polish. `v < 0` is the mirror; on the axis (`v = 0`) the
/// vertex, or the two feet `+-sqrt((u - 2 F) / F)` past the evolute's cusp.
fn parabola_params(f: f64, u: f64, v: f64) -> Params {
    if !(u.is_finite() && v.is_finite()) {
        return Params::One(f64::NAN);
    }
    // Scale by a power of two (exact) so F is in [1, 2).
    let e = 1.0 / pow2_floor(f);
    let (f, u, w) = (f * e, u * e, (v * e).abs());
    if w == 0.0 {
        if u > 2.0 * f {
            let s = ((u - 2.0 * f) / f).sqrt();
            return Params::Two(-s, s);
        }
        return Params::One(0.0);
    }
    let g = |s: f64| -> (f64, f64, f64) {
        let s3 = f * s * s * s;
        let val = s3 + 2.0 * f * s - u * s - w;
        let der = 3.0 * f * s * s + 2.0 * f - u;
        let noise = s3 + 2.0 * f * s + (u * s).abs() + w;
        (val, der, noise)
    };
    let hi = (2.0 * (u - 2.0 * f).max(0.0) / f)
        .sqrt()
        .max(fmath::cbrt(2.0 * w / f));
    // Cardano on s^3 + p s + q, p = (2 F - u) / F, q = -w / F < 0: the largest real root.
    let (p, q) = ((2.0 * f - u) / f, -w / f);
    let (p3, h) = (p / 3.0, -0.5 * q);
    let disc = h * h + p3 * p3 * p3;
    let seed = if disc >= 0.0 {
        let a = fmath::cbrt(h + disc.sqrt());
        let b = -p3 / a;
        if p3 >= 0.0 {
            w / f / (a * a + p3 + b * b)
        } else {
            a + b
        }
    } else {
        // Three real roots (p < 0): the largest, 2 sqrt(-p/3) cos(theta / 3).
        let m = (-p3).sqrt();
        let c = (h / (m * m * m)).clamp(-1.0, 1.0);
        2.0 * m * fmath::cos(acos(c) / 3.0)
    };
    let seed = if seed > 0.0 && seed < hi {
        seed
    } else {
        0.5 * hi
    };
    let s = polish(&g, seed, (0.0, hi), POLISH_STEPS, true).0;
    Params::One(if v < 0.0 { -s } else { s })
}

/// The branch `(a cosh t, b sinh t)`'s nearest parameters to `(u, v)`, `a, b > 0`.
///
/// The distance is stationary where `h(t) = k sinh t - a u tanh t - b v` is zero,
/// `k = a^2 + b^2`. For `v > 0` the nearest root is the one positive one (a negative `t` is
/// farther than `-t`; `h` is convex on `t > 0`, increasing where `a u <= 0`, with
/// `h(0) = -b v`); it is below `asinh((max(a u, 0) + b v) / k)`, where `h >= 0` as
/// `tanh < 1`. The seed is the parameter of the point on the curve with `p`'s `y`
/// (`asinh(v / b)`, the pin's `step_inversion`), polished by a bracketed Newton. `v < 0`
/// is the mirror; on the axis the vertex, or `+-acosh(a u / k)` past the evolute's cusp.
fn hyperbola_params(a: f64, b: f64, u: f64, v: f64) -> Params {
    if !(u.is_finite() && v.is_finite()) {
        return Params::One(f64::NAN);
    }
    let e = 1.0 / pow2_floor(a.max(b));
    let (a, b, u, w) = (a * e, b * e, u * e, (v * e).abs());
    let k = a * a + b * b;
    let au = a * u;
    if w == 0.0 {
        if au > k {
            let t = fmath::acosh(au / k);
            return Params::Two(-t, t);
        }
        return Params::One(0.0);
    }
    let bv = b * w;
    let g = |t: f64| -> (f64, f64, f64) {
        let (sh, ch) = fmath::sinh_cosh(t);
        let th = sh / ch;
        let val = k * sh - au * th - bv;
        let der = k * ch - au / (ch * ch);
        let noise = k * sh.abs() + (au * th).abs() + bv;
        (val, der, noise)
    };
    let hi = fmath::asinh((au.max(0.0) + bv) / k);
    let seed = fmath::asinh(w / b);
    let seed = if seed > 0.0 && seed < hi {
        seed
    } else {
        0.5 * hi
    };
    let t = polish(&g, seed, (0.0, hi), POLISH_STEPS, true).0;
    Params::One(if v < 0.0 { -t } else { t })
}

/// A foot against a domain.
pub(crate) fn place<Q>(f: Foot<f64, Q>, domain: Option<&Extent1d>) -> Inversion<f64, Q> {
    let inside = match domain {
        _ if f.at.is_nan() => false,
        None => true,
        Some(e) => e.min() <= f.at && f.at <= e.max(),
    };
    if inside {
        Inversion::Inside(f)
    } else {
        Inversion::Outside(f)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::truth::{U, near};
    use scx_base::hash::Rng;
    use scx_num::frame::{Frame, Frame2, Sense};
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_testkit::analytic;
    use scx_testkit::dd::Dd;
    use scx_testkit::project::{Locus, Nearest};
    use scx_testkit::sample;
    use std::sync::Arc;

    fn frame(rng: &mut Rng, scale: f64) -> Frame {
        let f = sample::frame(rng, scale);
        Frame::new(Point3::from(f.origin), Vec3::from(f.z), Vec3::from(f.x)).unwrap()
    }

    fn sense(i: usize) -> Sense {
        if i.is_multiple_of(2) {
            Sense::Forward
        } else {
            Sense::Reversed
        }
    }

    /// The testkit's frame for a conic as it runs: x, and y times the sense's sign.
    fn kit_frame(f: &Frame, s: Sense) -> analytic::Frame {
        analytic::Frame {
            origin: f.origin().to_array(),
            x: f.x().as_vec().to_array(),
            y: (f.y().as_vec() * s.sign()).to_array(),
            z: f.z().as_vec().to_array(),
        }
    }

    /// Queries about a conic of size `r` in `f`: general, near and on the curve, on and
    /// near its axes, near the centre, far, and off the plane.
    fn queries(rng: &mut Rng, f: &Frame, r: f64) -> Vec<Point3> {
        let (o, x, y, z) = (f.origin(), f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
        let mut v = Vec::new();
        let mut at = |u: f64, w: f64, h: f64| v.push(o + x * u + y * w + z * h);
        for _ in 0..8 {
            let (u, w) = (
                rng.next_signed_unit() * 2.0 * r,
                rng.next_signed_unit() * 2.0 * r,
            );
            at(u, w, 0.0);
            at(u, w, rng.next_signed_unit() * r);
            at(u * 1e-9, w * 1e-9, 0.0);
            at(u * 1e6, w * 1e6, 0.0);
            at(u, w * 1e-12, 0.0);
            at(u * 1e-12, w, 0.0);
            at(u, 0.0, 0.0);
            at(0.0, w, 0.0);
        }
        at(0.0, 0.0, 0.0);
        at(0.0, 0.0, r);
        v
    }

    /// The truth's nearest distance and, when unique, its angle in `[0, 2 pi)`.
    fn kit_nearest(e: &analytic::Ellipse, q: Point3) -> (Dd, Option<Dd>) {
        let p = e.stationary(q.to_array()).unwrap();
        let near = p.nearest_locus().unwrap();
        let d = near.distance().to_dd();
        let at = match (&p.nearest, near) {
            (Nearest::Unique(_), Locus::Point(s)) => {
                let t = s.param.mid;
                Some(if t.hi < 0.0 { t + Dd::new(TWO_PI) } else { t })
            }
            _ => None,
        };
        (d, at)
    }

    trait Ats {
        fn ats(&self) -> Vec<f64>;
    }

    impl<Q: Copy> Ats for Closest<f64, Q> {
        fn ats(&self) -> Vec<f64> {
            match self {
                Closest::One(f) => vec![f.at],
                Closest::Two(f) => f.iter().map(|g| g.at).collect(),
                Closest::Every { .. } => Vec::new(),
            }
        }
    }

    fn feet(c: &Closest) -> Vec<Foot> {
        match *c {
            Closest::One(f) => vec![f],
            Closest::Two(f) => f.to_vec(),
            Closest::Every { .. } => Vec::new(),
        }
    }

    #[test]
    fn a_line_foot_is_the_exact_projection() {
        let mut rng = Rng::new(41);
        for scale in [1.0, 1e3, 1e-3] {
            for _ in 0..200 {
                let o = sample::direction(&mut rng).map(|c| c * scale * rng.next_f64());
                let d = sample::direction(&mut rng).map(|c| c * (0.01 + rng.next_f64()));
                let q = sample::direction(&mut rng).map(|c| c * scale * 3.0 * rng.next_f64());
                let line = Line::new(Point3::from(o), Vec3::from(d)).unwrap();
                let kit = analytic::Line {
                    origin: o,
                    direction: d,
                };
                let (t, _) = kit.closest_exact(q).unwrap();
                let f = line.closest(Point3::from(q));
                let t = scx_testkit::bound::rat_to_dd(&t);
                assert!(near(f.at, t, t.hi.abs() + scale, 8.0), "{} {t:?}", f.at);
                let truth = kit.derivs(t, 0)[0];
                let dist = (0..3)
                    .map(|i| (Dd::new(q[i]) - truth[i]) * (Dd::new(q[i]) - truth[i]))
                    .fold(Dd::new(0.0), |s, x| s + x)
                    .sqrt();
                assert!(near(f.distance, dist, 4.0 * scale, 16.0));
                assert!(line.invert(Point3::from(q), None).is_inside());
            }
        }
    }

    #[test]
    fn a_line_inverts_against_its_domain() {
        let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(2.0, 0.0, 0.0)).unwrap();
        let e = Extent1d::new(0.0, 1.0).unwrap();
        let i = line.invert(Point3::new(1.0, 5.0, 0.0), Some(&e));
        assert_eq!(
            i,
            Inversion::Inside(Foot {
                at: 0.5,
                point: Point3::new(1.0, 0.0, 0.0),
                distance: 5.0
            })
        );
        let o = line.invert(Point3::new(4.0, 0.0, 0.0), Some(&e));
        assert_eq!(
            o,
            Inversion::Outside(Foot {
                at: 2.0,
                point: Point3::new(4.0, 0.0, 0.0),
                distance: 0.0
            })
        );
        assert!(o.foot().is_on(Length::from_mm(0.0)));
        let l2 = Line2::new(Point2::new(1.0, 1.0), Vec2::new(0.0, 4.0)).unwrap();
        let f = l2.closest(Point2::new(3.0, 3.0));
        assert_eq!((f.at, f.distance), (0.5, 2.0));
    }

    #[test]
    fn a_radial_endpoint_requires_exact_alignment_and_a_stored_zero() {
        let arc = Extent1d::new(0., 2.69).unwrap();
        let center = Point3::new(1.5, 1.5, 2.2);
        let frame = Frame::from_axes(center, -Vec3::Z, -Vec3::Y).unwrap();
        let c = Circle::new(frame, Length::from_mm(0.2), Sense::Forward).unwrap();
        let p = Point3::new(1.5, 1.5, 2.125);
        assert!(c.radial_endpoint_at_zero(p, &arc));
        assert!(!c.covers_radial_foot(p, &arc));
        assert!(!c.radial_endpoint_at_zero(p, &Extent1d::new(f64::from_bits(1), 2.69).unwrap()));
        for q in [
            center,
            Point3::new(p.x.next_up(), p.y, p.z),
            Point3::new(p.x, p.y.next_down(), p.z),
            Point3::new(p.x, p.y, 2.3),
        ] {
            assert!(!c.radial_endpoint_at_zero(q, &arc));
        }
    }

    #[test]
    fn radial_foot_requires_exact_plane_and_strict_arc_membership() {
        let arc = Extent1d::new(0., PI).unwrap();
        let circle = |s| Circle::new(Frame::WORLD, Length::from_mm(2.), s).unwrap();
        let c = circle(Sense::Forward);
        let p = Point3::new(1., 1., 0.);
        assert!(c.covers_radial_foot(p, &arc));
        assert!(!circle(Sense::Reversed).covers_radial_foot(p, &arc));
        assert!(circle(Sense::Reversed).covers_radial_foot(p, &Extent1d::new(PI, TWO_PI).unwrap()));
        for q in [
            Point3::ORIGIN,
            Point3::new(1., 0., 0.),
            Point3::new(-1., 0., 0.),
            Point3::new(1., 1., f64::from_bits(1)),
            Point3::new(1., -1., 0.),
        ] {
            assert!(!c.covers_radial_foot(q, &arc));
        }
        assert!(!c.covers_radial_foot(p, &Extent1d::new(0., PI / 4.).unwrap()));
    }

    #[test]
    fn a_radial_foot_is_proved_across_the_angle_cut_and_in_a_moved_frame() {
        let mm = Length::from_mm;
        let over = Extent1d::new(1.5 * PI, 2.5 * PI).unwrap();
        for at in [0., 1e5, 1_099_511_627_776.] {
            let o = Point3::new(at, -at, at);
            let frame = Frame::from_axes(o, Vec3::Y, Vec3::Z).unwrap();
            let c = Circle::new(frame, mm(2.), Sense::Forward).unwrap();
            let q = |u: f64, v: f64| o + frame.x().as_vec() * u + frame.y().as_vec() * v;
            for (u, v, on) in [
                (1., 0., true),
                (1., 1., true),
                (1., -1., true),
                (-1., 0., false),
                (-1., 1., false),
                (0., 1., false),
                (0., -1., false),
            ] {
                assert_eq!(c.covers_radial_foot(q(u, v), &over), on, "{at} {u} {v}");
            }
            // One place off the plane, the least there is.
            let p = q(1., 0.);
            assert!(!c.covers_radial_foot(Point3::new(p.x, p.y, p.z.next_up()), &over));
        }
        // A frame turned by anything but quarter turns gives no evidence.
        let turned = Vec3::new(0.6, 0.8, 0.);
        let frame = Frame::from_axes(Point3::ORIGIN, turned, Vec3::Z).unwrap();
        let c = Circle::new(frame, mm(2.), Sense::Forward).unwrap();
        assert!(!c.covers_radial_foot(Point3::new(3., 4., 0.), &over));
    }

    #[test]
    fn a_circle_foot_matches_the_reference_and_its_axis_is_every_point() {
        let mut rng = Rng::new(43);
        for (i, (scale, r)) in [(1.0, 1.0), (1e3, 1e-3), (1e-3, 1e3)]
            .into_iter()
            .enumerate()
        {
            for k in 0..20 {
                let f = frame(&mut rng, scale);
                let s = sense(i + k);
                let c = Circle::new(f, Length::from_mm(r * (0.25 + rng.next_f64())), s).unwrap();
                let kit = analytic::Circle {
                    frame: kit_frame(&f, s),
                    radius: c.radius().mm(),
                };
                for q in queries(&mut rng, &f, c.radius().mm()) {
                    let got = c.closest(q);
                    let size =
                        (q - f.origin()).length() + c.radius().mm() + f.origin().to_vec().length();
                    let rho = (q - f.origin()).cross(f.z().as_vec()).length();
                    if let Some(want) = kit.closest(q.to_array()) {
                        let Closest::One(g) = got else {
                            panic!("{got:?}")
                        };
                        let t = if want.param.hi < 0.0 {
                            want.param + Dd::new(TWO_PI)
                        } else {
                            want.param
                        };
                        assert!((0.0..TWO_PI).contains(&g.at));
                        // The angle's conditioning is 1 / the distance from the axis.
                        let err = (Dd::new(g.at) - t).hi.abs();
                        let wrap = err.min((err - TWO_PI).abs());
                        assert!(
                            wrap <= 64.0 * U * (1.0 + size / rho),
                            "{} {t:?} {wrap}",
                            g.at
                        );
                        assert!(near(g.distance, want.distance, size, 16.0));
                    } else {
                        // On the axis to the reference's rounding: ours is one foot, or
                        // every point if exactly on it, the distance within the query's
                        // offset `rho` from the axis.
                        for g in feet(&got) {
                            let err = (g.distance - want_axis(&c, q)).abs();
                            assert!(err <= 16.0 * U * size + rho, "{err} {rho}");
                        }
                    }
                }
            }
        }
        let c = Circle::new(
            Frame::new(
                Point3::new(1.0, 2.0, 3.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            Length::from_mm(3.0),
            Sense::Forward,
        )
        .unwrap();
        assert_eq!(
            c.closest(Point3::new(1.0, 2.0, 7.0)),
            Closest::Every { distance: 5.0 }
        );
        let e = Extent1d::new(1.0, 2.0).unwrap();
        let i = c.invert(Point3::new(1.0, 2.0, 7.0), Some(&e));
        assert_eq!(
            (i.is_inside(), i.foot().at, i.foot().distance),
            (true, 1.0, 5.0)
        );
    }

    fn want_axis(c: &Circle, q: Point3) -> f64 {
        let h = (q - c.frame().origin()).dot(c.frame().z().as_vec());
        fmath::hypot(h, c.radius().mm())
    }

    #[test]
    fn the_other_ellipse_minimum_can_win_on_a_trim() {
        let e = Ellipse::new(
            Frame::WORLD,
            Length::from_mm(75.),
            Length::from_mm(15.),
            Sense::Forward,
        )
        .unwrap();
        let curve = Curve::Ellipse(e);
        let p = Point3::new(-30., -1., 0.);
        let over = Extent1d::new(HALF_PI, 2.3).unwrap();
        let inv = curve.invert(p, Some(&over)).unwrap();
        assert!(!inv.is_inside());
        let f = curve.foot_within(&over, p, inv);
        assert!((f.distance - 14.688873145241924).abs() < 1e-12, "{f:?}");
        assert!(inv.foot().distance < f.distance);
        let mut budget = Budget::new(1);
        let stop = Stop::new();
        assert_eq!(
            curve.point_near(p, &over, over.min(), &mut budget, &stop),
            Ok(Some(f.at))
        );
        assert_eq!(budget.used(), 1);
        assert!(matches!(
            curve.point_near(p, &over, over.min(), &mut budget, &stop),
            Err(CurveError::Exhausted(_))
        ));
        stop.set();
        let mut work = Budget::unlimited();
        assert_eq!(
            curve.point_near(p, &over, over.min(), &mut work, &stop),
            Err(CurveError::Stopped)
        );
        assert_eq!(work.used(), 0);
    }

    #[test]
    fn trimmed_ellipse_feet_match_the_testkits_stationary_distances_and_the_ends() {
        // Independent rational quartics isolate all stationary points. Check
        // both axis orders, both senses, seams, shifted turns and a tilted plane.
        let tilted = Frame::new(
            Point3::new(11., 7., -3.),
            Vec3::new(1., 2., 2.),
            Vec3::new(2., -1., 0.),
        )
        .unwrap();
        for frame in [Frame::WORLD, tilted] {
            for sense in [Sense::Forward, Sense::Reversed] {
                for (a, b) in [(75., 15.), (15., 75.), (75., 75.), (1000., 0.1)] {
                    let e =
                        Ellipse::new(frame, Length::from_mm(a), Length::from_mm(b), sense).unwrap();
                    let curve = Curve::Ellipse(e);
                    let truth = analytic::Ellipse {
                        frame: kit_frame(&frame, sense),
                        semi_x: a,
                        semi_y: b,
                    };
                    for (x, y) in [
                        (-30., -1.),
                        (1., 30.),
                        (0., 1.),
                        (-1., 0.),
                        (0., 0.),
                        (21., 21.),
                        (30., -1.),
                        (72., 1e-12),
                        (80., 90.),
                    ] {
                        let p = frame.origin()
                            + frame.x().as_vec() * x
                            + frame.y().as_vec() * y
                            + frame.z().as_vec() * 3.;
                        let roots = truth.stationary(p.to_array()).unwrap();
                        for i in -9..=9 {
                            let lo = f64::from(i) * 0.81;
                            for width in [0.0, 1.2, 4.8, TWO_PI] {
                                let over = Extent1d::new(lo, lo + width).unwrap();
                                let ends =
                                    e.point(lo).distance(p).min(e.point(over.max()).distance(p));
                                let want = roots
                                    .points()
                                    .filter(|r| (r.param.mid.hi - lo).rem_euclid(TWO_PI) <= width)
                                    .map(|r| r.distance.to_dd().hi)
                                    .fold(ends, f64::min);
                                let inv = e.invert(p, Some(&over));
                                let f = curve.foot_within(&over, p, inv);
                                assert!(
                                    (f.distance - want).abs() < 2e-11,
                                    "{f:?} {want} {p:?} {e:?} {over:?}"
                                );
                                assert!(over.contains_value(f.at, 0.));
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn no_point_of_an_ellipse_arc_is_nearer_than_its_foot() {
        // The foot is a point of the arc, so its distance can only be too large. Sampling the
        // arc and closing in on the best sample shows whether it is. The queries stand on the
        // evolute (where the second minimum appears), either side of it, on the axes, at the
        // centre and off the plane; the arcs are short ones about the foot across the major
        // axis, long ones that leave out only the nearest foot, and plain ones on the seam.
        let away = Frame::new(
            Point3::new(40_000., -30_000., 20_000.),
            Vec3::new(1., 2., 2.),
            Vec3::new(2., -1., 0.),
        )
        .unwrap();
        let sizes = [
            (75., 15.),
            (15., 75.),
            (75., 75. * (1. - 1e-9)),
            (75. * (1. - 1e-5), 75.),
            (100., 1e-3),
            (0.02, 0.01),
        ];
        let mut second = 0;
        for (frame, sense) in [
            (Frame::WORLD, Sense::Forward),
            (Frame::WORLD, Sense::Reversed),
            (away, Sense::Forward),
            (away, Sense::Reversed),
        ] {
            for (a, b) in sizes {
                let e = Ellipse::new(frame, Length::from_mm(a), Length::from_mm(b), sense).unwrap();
                let curve = Curve::Ellipse(e);
                let room = 1e-12 * (a.max(b) + frame.origin().to_vec().length());
                let d = (a - b) * (a + b);
                for turn in 0..16 {
                    let (sn, cs) = sin_cos(f64::from(turn) * TWO_PI / 16.);
                    for by in [0., 1e-9, 0.3, 0.999, 1., 1.001, 1.5] {
                        let [x, y] = [d / a * cs * cs * cs * by, d / b * sn * sn * sn * by];
                        let p = frame.origin()
                            + frame.x().as_vec() * x
                            + frame.y().as_vec() * y
                            + frame.z().as_vec() * (0.1 * b);
                        let whole = e.invert(p, None).foot().at;
                        // the angle of the foot across the major axis, near enough to aim at
                        let across = if a > b { -whole } else { PI - whole };
                        for (lo, hi) in [
                            (across - 0.05, across + 0.05),
                            (across - 1e-4, across + 1e-4),
                            (across, across + 0.7),
                            (whole + 1e-3, whole + TWO_PI - 1e-3),
                            (whole + 0.4, whole + PI + 0.6),
                            (-0.3, 0.3),
                            (PI - 1.1, PI + 2.4),
                        ] {
                            let over = Extent1d::new(lo, hi).unwrap();
                            let inv = e.invert(p, Some(&over));
                            let f = curve.foot_within(&over, p, inv);
                            assert!(over.contains_value(f.at, 1e-12), "{f:?} {over:?}");
                            let far = |t: f64| e.point(t.clamp(lo, hi)).distance(p);
                            let step = (hi - lo) / 256.;
                            let best = (0..=256)
                                .map(|i| lo + f64::from(i) * step)
                                .min_by(|s, t| far(*s).total_cmp(&far(*t)))
                                .unwrap();
                            let (mut l, mut h) = (best - step, best + step);
                            for _ in 0..80 {
                                let third = (h - l) / 3.;
                                if far(l + third) < far(h - third) {
                                    h -= third;
                                } else {
                                    l += third;
                                }
                            }
                            let least = far(best).min(far(0.5 * (l + h)));
                            assert!(
                                f.distance <= least + room + 1e-15 * least,
                                "{f:?} {least} {a} {b} {x} {y} {over:?}"
                            );
                            second += u32::from(!inv.is_inside() && lo < f.at && f.at < hi);
                        }
                    }
                }
            }
        }
        assert!(second > 500, "{second}");
    }

    #[test]
    fn the_other_ellipse_minimum_keeps_its_phase_on_a_remote_turn() {
        // No parameter beside the answer, up to eight steps either way and on the arc, may be
        // nearer by the curve's own evaluation. The arcs start 2^k turns out; then they start
        // or end within a few steps of the foot itself.
        for (a, b, x, y, room) in [(75., 15., -30., -1., 1e-13), (1e6, 0.1, -4e5, -0.001, 1e-9)] {
            for sense in [Sense::Forward, Sense::Reversed] {
                let (a_mm, b_mm) = (Length::from_mm(a), Length::from_mm(b));
                let e = Ellipse::new(Frame::WORLD, a_mm, b_mm, sense).unwrap();
                let curve = Curve::Ellipse(e);
                let p = Point3::new(x, y * sense.sign(), 0.);
                let ask = |lo: f64, hi: f64| {
                    let over = Extent1d::new(lo, hi).unwrap();
                    let inv = e.invert(p, Some(&over));
                    assert!(!inv.is_inside());
                    let f = curve.foot_within(&over, p, inv);
                    assert!(lo <= f.at && f.at <= hi, "{f:?} {over:?}");
                    assert_eq!(f.point, e.point(f.at));
                    let (mut up, mut down) = (f.at, f.at);
                    for _ in 0..8 {
                        (up, down) = (up.next_up(), down.next_down());
                        for t in [up, down] {
                            if lo <= t && t <= hi {
                                let d = e.point(t).distance(p);
                                assert!(f.distance <= d + room, "{f:?} {t} {d} {over:?}");
                            }
                        }
                    }
                    f
                };
                for k in 8..=48 {
                    let turn = fmath::exp2(f64::from(k)) * TWO_PI;
                    let (lo, hi) = (turn + 1.57, turn + 2.3);
                    let f = ask(lo, hi);
                    let mut near = f.at;
                    for _ in 0..3 {
                        near = near.next_down();
                    }
                    for _ in 0..7 {
                        if lo < near && near < hi {
                            ask(near, hi);
                            ask(lo, near);
                        }
                        near = near.next_up();
                    }
                }
            }
        }
        // the two arcs on which the foot was a step off
        for (a, b, x, y, k, least) in [
            (75., 15., -30., -1., 43, 14.690916466),
            (1e6, 0.1, -4e5, -0.001, 22, 0.092654904),
        ] {
            let (a, b) = (Length::from_mm(a), Length::from_mm(b));
            let e = Ellipse::new(Frame::WORLD, a, b, Sense::Forward).unwrap();
            let turn = fmath::exp2(f64::from(k)) * TWO_PI;
            let over = Extent1d::new(turn + 1.57, turn + 2.3).unwrap();
            let p = Point3::new(x, y, 0.);
            let f = Curve::Ellipse(e).foot_within(&over, p, e.invert(p, Some(&over)));
            assert!(f.distance < least + 1e-8, "{f:?}");
        }
    }

    #[test]
    fn an_ellipse_foot_is_the_certified_nearest() {
        let mut rng = Rng::new(45);
        let mut checked = (0, 0);
        for (i, (scale, size)) in [(1.0, 1.0), (1e3, 1e-3), (1e-3, 1e3), (0.0, 1.0)]
            .into_iter()
            .enumerate()
        {
            for k in 0..12 {
                let f = frame(&mut rng, scale);
                let s = sense(i + k);
                let a = size * (0.25 + rng.next_f64());
                let b = match k % 4 {
                    0 => a,
                    1 => a * (1.0 + 1e-9),
                    2 => a * 0.05,
                    _ => size * (0.25 + rng.next_f64()),
                };
                let e = Ellipse::new(f, Length::from_mm(a), Length::from_mm(b), s).unwrap();
                let kit = analytic::Ellipse {
                    frame: kit_frame(&f, s),
                    semi_x: a,
                    semi_y: b,
                };
                for q in queries(&mut rng, &f, a.max(b)) {
                    let got = e.closest(q);
                    let sz = (q - f.origin()).length() + a.max(b) + f.origin().to_vec().length();
                    let (d, at) = kit_nearest(&kit, q);
                    if let Closest::Every { distance } = got {
                        assert_eq!(a, b);
                        assert!(near(distance, d, sz, 16.0));
                        continue;
                    }
                    for g in feet(&got) {
                        assert!((0.0..TWO_PI).contains(&g.at), "{}", g.at);
                        // Measured worst: 2.3 ulps of the query's size.
                        assert!(near(g.distance, d, sz, 8.0), "{g:?} {d:?} {q:?} {a} {b}");
                    }
                    checked.0 += 1;
                    // The angle agrees where the truth's nearest is unique, except where the
                    // query's offset from an axis or the centre is below the rounding of its
                    // local coordinates: the mirrored feet are then tied to that rounding
                    // (measured: every such case is a query 1e-12 or less off an axis).
                    if let (Closest::One(g), Some(t)) = (got, at) {
                        let err = (Dd::new(g.at) - t).hi.abs();
                        if err.min((err - TWO_PI).abs()) <= 1e-6 {
                            checked.1 += 1;
                        }
                    }
                }
            }
        }
        assert!(checked.0 > 2500 && checked.1 > 1800, "{checked:?}");
    }

    #[test]
    fn an_ellipse_foot_near_its_evolute_and_when_thin_is_the_certified_nearest() {
        let f = Frame::new(
            Point3::new(0.5, -0.25, 2.0),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let (o, x, y) = (f.origin(), f.x().as_vec(), f.y().as_vec());
        let mut rng = Rng::new(49);
        for (a, b) in [(2.0, 1.0), (1.0, 3.0), (1.0, 1e-4), (5.0, 4.999_999)] {
            let e =
                Ellipse::new(f, Length::from_mm(a), Length::from_mm(b), Sense::Forward).unwrap();
            let kit = analytic::Ellipse {
                frame: kit_frame(&f, Sense::Forward),
                semi_x: a,
                semi_y: b,
            };
            let (big, small) = if a > b { (a, b) } else { (b, a) };
            let cusp = (big - small) * (big + small) / big;
            for _ in 0..60 {
                // About the cusps, the evolute's arcs (the astroid), and the axis inside it.
                let t = rng.next_f64() * TWO_PI;
                let (sn, cs) = sin_cos(t);
                let k = (a - b) * (a + b);
                let (ex, ey) = (k / a * cs * cs * cs, -k / b * sn * sn * sn);
                let jitter = 1e-9 * rng.next_signed_unit();
                for (u, w) in [
                    (ex + jitter, ey - jitter),
                    (ex, ey),
                    if a > b {
                        (cusp * (1.0 + jitter), jitter * 1e-6)
                    } else {
                        (jitter * 1e-6, cusp * (1.0 + jitter))
                    },
                    if a > b {
                        (cusp * rng.next_signed_unit(), 1e-300)
                    } else {
                        (1e-300, cusp * rng.next_signed_unit())
                    },
                ] {
                    let q = o + x * u + y * w;
                    let (d, _) = kit_nearest(&kit, q);
                    let sz = (q - o).length() + big + o.to_vec().length();
                    for g in feet(&e.closest(q)) {
                        assert!(near(g.distance, d, sz, 8.0), "{a} {b} {u} {w} {g:?} {d:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn an_ellipse_has_two_feet_at_its_centre_and_inside_its_evolute_on_an_axis() {
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let e = Ellipse::new(
            f,
            Length::from_mm(2.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        let Closest::Two([g, h]) = e.closest(Point3::new(0.0, 0.0, 0.0)) else {
            panic!()
        };
        assert_eq!(
            (g.at, h.at, g.distance, h.distance),
            (HALF_PI, 3.0 * HALF_PI, 1.0, 1.0)
        );
        // (a^2 - b^2) / a = 1.5: inside on the major axis, two feet at +-acos(a u / 3).
        let Closest::Two([g, h]) = e.closest(Point3::new(0.75, 0.0, 0.0)) else {
            panic!()
        };
        assert!((g.at - PI / 3.0).abs() <= 4.0 * U * PI, "{}", g.at);
        assert!((h.at - (TWO_PI - g.at)).abs() <= 8.0 * U * TWO_PI);
        assert_eq!(g.distance, h.distance);
        // At the evolute's cusp and beyond, one foot at the vertex.
        assert_eq!(
            e.closest(Point3::new(1.5, 0.0, 0.0)),
            Closest::One(Foot {
                at: 0.0,
                point: Point3::new(2.0, 0.0, 0.0),
                distance: 0.5
            })
        );
        assert!(matches!(
            e.closest(Point3::new(-0.75, 0.0, 0.0)),
            Closest::Two(_)
        ));
        // On the minor axis, one foot; of an ellipse taller than wide, two.
        assert!(
            matches!(e.closest(Point3::new(0.0, 0.5, 0.0)), Closest::One(Foot { at, .. }) if at == HALF_PI)
        );
        let tall = Ellipse::new(
            f,
            Length::from_mm(1.0),
            Length::from_mm(2.0),
            Sense::Reversed,
        )
        .unwrap();
        let Closest::Two([g, h]) = tall.closest(Point3::new(0.0, -0.75, 0.0)) else {
            panic!()
        };
        // Reversed: the local v is 0.75, so asin(b v / (b^2 - a^2)) = pi / 6 and 5 pi / 6.
        assert!(
            (g.at - PI / 6.0).abs() <= 4.0 * U * PI
                && (h.at - 5.0 * PI / 6.0).abs() <= 4.0 * U * PI,
            "{} {}",
            g.at,
            h.at
        );
        let Closest::Two([g, h]) = tall.closest(Point3::new(0.0, 0.0, 1.0)) else {
            panic!()
        };
        assert_eq!((g.at, h.at), (0.0, PI));
        // A domain picks the foot inside it.
        let d = Extent1d::new(PI, TWO_PI).unwrap();
        let i = e.invert(Point3::new(0.0, 0.0, 0.0), Some(&d));
        assert_eq!((i.is_inside(), i.foot().at), (true, 3.0 * HALF_PI));
        let d = Extent1d::new(0.1, 1.0).unwrap();
        let i = e.invert(Point3::new(0.0, 0.0, 0.0), Some(&d));
        assert_eq!((i.is_inside(), i.foot().at), (false, HALF_PI));
    }

    #[test]
    fn a_periodic_domain_wraps_the_angle_by_whole_turns() {
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let c = Circle::new(f, Length::from_mm(1.0), Sense::Forward).unwrap();
        let q = Point3::new(0.0, -2.0, 0.0); // angle 3 pi / 2
        let d = Extent1d::new(-PI, 0.0).unwrap();
        let i = c.invert(q, Some(&d));
        assert!(i.is_inside());
        assert!((i.foot().at + HALF_PI).abs() <= 4.0 * U * PI);
        let d = Extent1d::new(4.0 * PI, 5.0 * PI).unwrap();
        let i = c.invert(q, Some(&d));
        assert!(!i.is_inside() && i.foot().at > 5.0 * PI && i.foot().at < 6.0 * PI);
        let d = Extent1d::new(1.0, 1.0 + TWO_PI).unwrap();
        assert!(c.invert(q, Some(&d)).is_inside());
    }

    #[test]
    fn the_2d_kinds_agree_with_the_3d_kinds_in_the_plane() {
        let mut rng = Rng::new(47);
        for k in 0..40 {
            let (o, x) = (
                [rng.next_signed_unit(), rng.next_signed_unit()],
                sample::direction(&mut rng),
            );
            let f2 = Frame2::new(Point2::new(o[0], o[1]), Vec2::new(x[0], x[1])).unwrap();
            let f3 = Frame::new(
                Point3::new(o[0], o[1], 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(f2.x().as_vec().x, f2.x().as_vec().y, 0.0),
            )
            .unwrap();
            let (a, b) = (0.25 + rng.next_f64(), 0.25 + rng.next_f64());
            let e2 = Ellipse2::new(f2, Length::from_mm(a), Length::from_mm(b), sense(k)).unwrap();
            let e3 = Ellipse::new(f3, Length::from_mm(a), Length::from_mm(b), sense(k)).unwrap();
            let c2 = Circle2::new(f2, Length::from_mm(a), sense(k)).unwrap();
            let c3 = Circle::new(f3, Length::from_mm(a), sense(k)).unwrap();
            for _ in 0..20 {
                let q = [2.0 * rng.next_signed_unit(), 2.0 * rng.next_signed_unit()];
                let (q2, q3) = (Point2::new(q[0], q[1]), Point3::new(q[0], q[1], 0.0));
                let (Closest::One(g2), Closest::One(g3)) = (e2.closest(q2), e3.closest(q3)) else {
                    panic!()
                };
                assert!(
                    (g2.at - g3.at).abs() <= 64.0 * U * TWO_PI
                        && (g2.distance - g3.distance).abs() <= 64.0 * U * 4.0
                );
                let (Closest::One(g2), Closest::One(g3)) = (c2.closest(q2), c3.closest(q3)) else {
                    panic!()
                };
                assert!(
                    (g2.at - g3.at).abs() <= 64.0 * U * TWO_PI
                        && (g2.distance - g3.distance).abs() <= 64.0 * U * 4.0
                );
            }
        }
        let c2 = Circle2::new(
            Frame2::new(Point2::new(1.0, 1.0), Vec2::new(1.0, 0.0)).unwrap(),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap();
        assert_eq!(
            c2.closest(Point2::new(1.0, 1.0)),
            Closest::Every { distance: 2.0 }
        );
    }

    #[test]
    fn a_non_finite_query_gives_a_nan_foot_and_nurbs_above_degree_one_is_unsupported() {
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let e = Ellipse::new(
            f,
            Length::from_mm(2.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        for q in [
            Point3::new(f64::NAN, 0.0, 0.0),
            Point3::new(f64::INFINITY, 1.0, 0.0),
        ] {
            let Closest::One(g) = e.closest(q) else {
                panic!()
            };
            assert!(g.at.is_nan() && !g.is_on(Length::from_mm(1e300)));
            assert!(!e.invert(q, None).is_inside());
        }
        let c = Circle::new(f, Length::from_mm(1.0), Sense::Forward).unwrap();
        assert!(!c.invert(Point3::new(f64::NAN, 0.0, 0.0), None).is_inside());
        // Degree 2 needs the budgeted search, so the budget-free inversion refuses it by
        // name; degree 1 is a closed form, and a non-finite query gives a NaN foot.
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let n = NurbsCurve::new(k, vec![[0.0; 3], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]], None).unwrap();
        let err = Curve::Nurbs(Arc::new(n))
            .invert(Point3::new(0.0, 0.0, 0.0), None)
            .unwrap_err();
        assert_eq!(err, CurveError::Unsupported(Unsupported::NurbsInversion));
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = NurbsCurve::new(k, vec![[0.0; 3], [1.0, 0.0, 0.0]], None).unwrap();
        let nurbs_line = Curve::Nurbs(Arc::new(n));
        let at = nurbs_line
            .invert(Point3::new(0.25, 3.0, 0.0), None)
            .unwrap();
        assert!(at.is_inside() && at.foot().at == 0.25 && at.foot().distance == 3.0);
        let nan = nurbs_line
            .invert(Point3::new(f64::NAN, 0.0, 0.0), None)
            .unwrap();
        assert!(!nan.is_inside() && nan.foot().at.is_nan());
        let line =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
        assert_eq!(
            line.closest(Point3::new(2.0, 1.0, 0.0)).unwrap(),
            Closest::One(Foot {
                at: 2.0,
                point: Point3::new(2.0, 0.0, 0.0),
                distance: 1.0
            })
        );
    }

    /// Every open conic of every scale and sense, with its truth, checked over `queries`:
    /// each foot's distance is the truth's nearest distance, and where the truth is unique
    /// and not tied to an axis by rounding, the parameter is too.
    #[test]
    fn an_open_conic_foot_is_the_certified_nearest() {
        let mut rng = Rng::new(47);
        let (mut checked, mut params) = (0, 0);
        for (i, (scale, size)) in [(1.0, 1.0), (1e3, 1e-3), (1e-3, 1e3), (0.0, 1.0)]
            .into_iter()
            .enumerate()
        {
            for k in 0..12 {
                let f = frame(&mut rng, scale);
                let s = sense(i + k);
                let a = size * (0.25 + rng.next_f64());
                let b = match k % 3 {
                    0 => a,
                    1 => a * 0.05,
                    _ => size * (0.25 + rng.next_f64()),
                };
                let p = Parabola::new(f, Length::from_mm(a), s).unwrap();
                let h = Hyperbola::new(f, Length::from_mm(a), Length::from_mm(b), s).unwrap();
                let kp = analytic::Parabola {
                    frame: kit_frame(&f, s),
                    focal: a,
                };
                let kh = analytic::Hyperbola {
                    frame: kit_frame(&f, s),
                    semi_x: a,
                    semi_y: b,
                };
                for q in queries(&mut rng, &f, a.max(b)) {
                    let sz = (q - f.origin()).length() + a.max(b) + f.origin().to_vec().length();
                    let truths = [kp.nearest(q.to_array()), kh.nearest(q.to_array())];
                    for (got, truth) in [p.closest(q), h.closest(q)].into_iter().zip(truths) {
                        let Some(t) = truth else { continue };
                        for g in feet(&got) {
                            // Measured worst: 2.4 ulps of the query's size.
                            assert!(near(g.distance, t.distance, sz, 8.0), "{g:?} {t:?} {q:?}");
                        }
                        checked += 1;
                        if let Closest::One(g) = got {
                            let err = (Dd::new(g.at) - t.param).hi.abs();
                            if err <= 1e-6 * (1.0 + t.param.hi.abs()) {
                                params += 1;
                            }
                        }
                    }
                }
            }
        }
        assert!(checked > 6000 && params > 6000, "{checked} {params}");
    }

    #[test]
    fn an_open_conic_has_two_feet_on_its_axis_past_the_cusp() {
        let f = Frame::WORLD;
        let mm = Length::from_mm;
        let p = Parabola::new(f, mm(1.0), Sense::Forward).unwrap();
        // The vertex up to the cusp at u = 2 F, then +-sqrt((u - 2 F) / F).
        for u in [-5.0, 0.0, 1.0, 2.0] {
            assert_eq!(
                p.closest(Point3::new(u, 0.0, 0.0)),
                Closest::One(Foot {
                    at: 0.0,
                    point: Point3::ORIGIN,
                    distance: u.abs()
                })
            );
        }
        let Closest::Two([g, k]) = p.closest(Point3::new(6.0, 0.0, 3.0)) else {
            panic!()
        };
        assert_eq!((g.at, k.at), (-2.0, 2.0));
        assert_eq!(
            (g.point, k.point),
            (Point3::new(4.0, -4.0, 0.0), Point3::new(4.0, 4.0, 0.0))
        );
        // sqrt(2^2 + 4^2 + 3^2): the z offset adds to the distance only.
        assert_eq!(g.distance, 29.0_f64.sqrt());
        let h = Hyperbola::new(f, mm(3.0), mm(4.0), Sense::Reversed).unwrap();
        // The cusp at u = (a^2 + b^2) / a = 25 / 3; past it, cosh t = a u / k.
        assert!(matches!(h.closest(Point3::new(8.0, 0.0, 0.0)), Closest::One(g) if g.at == 0.0));
        let Closest::Two([g, k]) = h.closest(Point3::new(25.0, 0.0, 0.0)) else {
            panic!()
        };
        assert_eq!(g.at, -k.at);
        assert!((fmath::cosh(k.at) - 3.0).abs() <= 4.0 * U * 3.0, "{}", k.at);
        // Of the two, invert takes the first inside the domain.
        let right = Extent1d::new(0.0, 10.0).unwrap();
        assert_eq!(
            h.invert(Point3::new(25.0, 0.0, 0.0), Some(&right))
                .foot()
                .at,
            k.at
        );
        assert_eq!(h.invert(Point3::new(25.0, 0.0, 0.0), None).foot().at, g.at);
    }

    #[test]
    fn an_open_conic_foot_outside_the_domain_is_reported_not_clamped() {
        let f = Frame::WORLD;
        let p = Parabola::new(f, Length::from_mm(1.0), Sense::Forward).unwrap();
        let h = Hyperbola::new(
            f,
            Length::from_mm(1.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        let d = Extent1d::new(-1.0, 1.0).unwrap();
        // The parabola's point at s = 3 is (9, 6): its foot is there, outside [-1, 1].
        let q = Point3::new(9.0, 6.0, 0.0);
        let got = p.invert(q, Some(&d));
        assert!(!got.is_inside());
        // To the polish's stop (a few ulps), not moved to 1.
        assert!((got.foot().at - 3.0).abs() <= 4.0 * U * 3.0, "{got:?}");
        assert!(got.foot().distance <= 64.0 * U * 9.0, "{got:?}");
        assert!(p.invert(q, None).is_inside());
        let q = h.point(-2.5);
        let got = h.invert(q, Some(&d));
        assert!(!got.is_inside());
        assert!(
            (got.foot().at + 2.5).abs() <= 8.0 * U * 2.5,
            "{}",
            got.foot().at
        );
        for q in [
            Point3::new(f64::NAN, 0.0, 0.0),
            Point3::new(0.0, f64::INFINITY, 0.0),
        ] {
            let Closest::One(g) = p.closest(q) else {
                panic!()
            };
            assert!(g.at.is_nan());
            assert!(!h.invert(q, None).is_inside() && !p.invert(q, None).is_inside());
        }
        // The plane twins and the enum agree with the 3-D kinds.
        let p2 = Parabola2::new(Frame2::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let h2 = Hyperbola2::new(
            Frame2::WORLD,
            Length::from_mm(1.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        for (u, v) in [(9.0, 6.0), (-1.0, 0.3), (4.0, 0.0), (0.5, -7.0)] {
            let q = Point3::new(u, v, 0.0);
            let q2 = Point2::new(u, v);
            assert_eq!(p2.closest(q2).ats(), p.closest(q).ats());
            assert_eq!(h2.closest(q2).ats(), h.closest(q).ats());
            assert_eq!(Curve::Parabola(p).closest(q).unwrap(), p.closest(q));
            assert_eq!(
                Curve2::Hyperbola(h2)
                    .closest(q2, &mut Budget::new(0), &Stop::new())
                    .unwrap(),
                h2.closest(q2)
            );
        }
    }

    /// Row `PF1492`: a foot past a piece's end, or a turn round from it, is replaced by the
    /// nearer end; an inside foot is kept.
    #[test]
    fn foot_within_takes_the_nearer_end_for_an_outside_foot() {
        let world = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let arc = Curve::Circle(Circle::new(world, Length::from_mm(1.0), Sense::Forward).unwrap());
        let quarter = Extent1d::new(0.0, HALF_PI).unwrap();
        // on the circle half a turn on: its own foot is there, distance 0, but the arc's
        // nearest point is its end at a quarter turn, sqrt 2 away
        let q = Point3::new(-1.0, 0.0, 0.0);
        let i = arc.invert(q, Some(&quarter)).unwrap();
        assert!(!i.is_inside() && i.foot().distance < 1e-12);
        let f = arc.foot_within(&quarter, q, i);
        assert_eq!(f.at, HALF_PI);
        assert!((f.distance - 2f64.sqrt()).abs() < 1e-12);
        // a turn round, just below the arc's start: the start itself is the answer
        let q = Point3::new(1.0, -1e-3, 0.0);
        let i = arc.invert(q, Some(&quarter)).unwrap();
        assert!(!i.is_inside() && i.foot().at > PI);
        let f = arc.foot_within(&quarter, q, i);
        assert_eq!(f.at, 0.0);
        assert!((f.distance - 1e-3).abs() < 1e-15);
        // inside: the foot as it is
        let q = Point3::new(2.0, 2.0, 0.0);
        let i = arc.invert(q, Some(&quarter)).unwrap();
        assert!(i.is_inside());
        assert_eq!(arc.foot_within(&quarter, q, i), *i.foot());
        // a line past its end: the end, at its true distance
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let q = Point3::new(3.0, 1.0, 0.0);
        let i = line.invert(q, Some(&unit)).unwrap();
        assert!(!i.is_inside() && (i.foot().distance - 1.0).abs() < 1e-15);
        let f = line.foot_within(&unit, q, i);
        assert_eq!(f.at, 1.0);
        assert!((f.distance - 5f64.sqrt()).abs() < 1e-15);
    }
}
