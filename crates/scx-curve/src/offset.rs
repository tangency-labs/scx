// Written for solidcorex. Apache-2.0.
//! A curve offset sideways in a plane: each point moved `d` along `C'(t) x n`, to the curve's
//! right seen from the normal `n` (research 88, area curve slice 2).
//!
//! Ported from the pin's `CreateSimpleOffset` family (`Line::create_simple_offset`,
//! `Ellipse::create_simple_offset`, `BSplineCurve::create_simple_offset` and
//! `create_simple_offset_with`) and the offset curve kind it approximated
//! (`curve/offset_curve.rs`, `OffsetCurve::evaluate_point`: `C + d (C' x n) / |C' x n|`).
//!
//! - **Line:** exact, the line moved by `d (v x n) / |v x n|`; its parameter unchanged.
//! - **Circle** whose axis is the normal: exact, the circle of radius `r + d` about the same
//!   centre (`r - d` where the axis, taken along the circle's sense, is against the normal),
//!   turned half a turn where that is negative so every parameter keeps its point. A circle
//!   whose axis is off the normal by an angle `phi` is still answered by that circle where
//!   `|d| 2 sin(phi / 2)` (the most the offset direction turns from the radius, since the
//!   tangent is square to the axis) fits within the accuracy asked; otherwise it is fitted.
//! - **Any other curve:** the offset of its exact NURBS form ([`Curve::nurbs_form`]) fitted
//!   as a cubic with FT3's certified fit ([`fit_within`]), its end directions held to the
//!   offset's own, every span proved within the accuracy less the form's rounding. Its
//!   parameter is the form's ([`PlanarOffset::map`]).
//!
//! Against the pin:
//!
//! - The pin approximated with sampled cubic Hermite spans (`ApproximateCurve`'s
//!   `test_span_accuracy`) and returned the sampled gap for the caller to compare; here every
//!   span is certified, and an offset not proved within the accuracy is refused
//!   ([`OffsetError::NotWithin`]).
//! - The pin refused any curve with a tangent break (continuity `C0`, `SM_ANG_TOL_DEG`); here
//!   a break is refused only where the offset itself jumps by more than the accuracy
//!   ([`OffsetError::Kink`]): the jump is the decision, not an angle.
//! - The pin recognised a B-spline arc by sampling it (`IsArc`, 11 points); here an arc is a
//!   [`Circle`] and is offset exactly, and a NURBS curve is always fitted.
//! - A circle whose offset radius is smaller than the accuracy: the pin made a point curve;
//!   scx has no point curve, so the circle of that radius is made, or refused by
//!   [`Circle::new`] at the pin's `EFF_ZERO`.
//!
//! **Methods** ([`OffsetMethod`], ruled 12-08 for PF2149: one planar-offset home). The
//! default, [`OffsetMethod::Fit`], is the route above. [`OffsetMethod::Hermite`] is the pin's
//! `nurbs::planar_offset` (#27558, [`hermite`]): for a polynomial NURBS curve lying in a plane
//! square to the normal, one compact quintic on the curve's own parameter, each of the curve's
//! knots among its knots, proved by a Bernstein certificate. The blend's closed-form round
//! between a plane and an extruded wall takes it for its plane row.

pub mod hermite;
pub mod moved_end;

use core::fmt;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::jet::Jet2;
use scx_num::trig::Trig;
use scx_num::units::Length;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_nurbs::arc_length::point_rounding;
use scx_nurbs::fit::{CurveFn, Ended, FitAim, FitError, fit_within};
use scx_nurbs::{Approach, NurbsCurve};

use crate::nurbs_form::FormMap;
use crate::{Circle, Curve, CurveError, Line};

/// A curve offset in a plane ([`Curve::planar_offset`]).
#[derive(Debug, Clone, PartialEq)]
pub struct PlanarOffset {
    /// The offset curve.
    pub curve: Curve,
    /// Its extent: the one asked where the offset keeps the curve's parameter, the form's
    /// domain where it was fitted.
    pub over: Extent1d,
    /// The map from the curve's parameter to the offset's: the point at `t` moves to the
    /// offset's point at `map.to_form(t)`.
    pub map: FormMap,
    /// A bound, every rounding counted, on the distance from the offset's point at
    /// `map.to_form(t)` to the exact offset of the curve's point at `t`.
    pub bound: f64,
    /// What the offset owes: [`Owed::PinRetry`] where [`OffsetMethod::Hermite`]'s refit took
    /// the pin's second budget or kept the dense fit (RD80); `None` otherwise.
    pub owed: Option<Owed>,
}

/// How [`Curve::planar_offset_by`] makes a curve's offset (module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum OffsetMethod {
    /// Lines and circles exactly, any other curve's NURBS form fitted as a cubic by the
    /// certified fit ([`Curve::planar_offset`]).
    #[default]
    Fit,
    /// The pin's compact quintic ([`hermite`]) of a polynomial NURBS form lying in a plane
    /// square to the normal, on the form's own parameter with every knot of it held.
    Hermite,
}

/// Why a curve has no offset in a plane.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum OffsetError {
    /// The distance is not finite.
    Distance {
        /// The distance given.
        distance: f64,
    },
    /// The accuracy is not a positive length, or not above the rounding of the curve's form.
    Accuracy {
        /// The accuracy asked.
        within: f64,
        /// The rounding of the form, which the accuracy must exceed.
        rounding: f64,
    },
    /// The tangent is along the normal (or zero) at `at`: no sideways direction.
    Direction {
        /// The curve's parameter.
        at: f64,
    },
    /// The offset jumps by more than the accuracy at the tangent break `at` (the curve's
    /// form's parameter).
    Kink {
        /// The break, on the form's parameter.
        at: f64,
        /// How far the offset's two sides are apart there.
        jump: f64,
    },
    /// The fit failed.
    Fit(FitError),
    /// [`OffsetMethod::Hermite`] made no fit, by name.
    Hermite(hermite::Refusal),
    /// [`OffsetMethod::Hermite`] was asked of a curve not in a plane square to the normal.
    NotPlanar {
        /// How far its control points stand off one such plane.
        off: f64,
    },
    /// The fit was not proved within the accuracy.
    NotWithin {
        /// Why the fit's search stopped.
        ended: Ended,
        /// The bound it reached.
        bound: f64,
    },
}

impl OffsetError {
    /// The error's kind: [`ErrorKind::Refused`], or the fit's own.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Fit(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Distance { .. } => "offset_distance",
            Self::Accuracy { .. } => "offset_accuracy",
            Self::Direction { .. } => "offset_direction",
            Self::Kink { .. } => "offset_kink",
            Self::Fit(e) => e.name(),
            Self::Hermite(r) => r.name(),
            Self::NotPlanar { .. } => "offset_not_planar",
            Self::NotWithin { .. } => "offset_not_within",
        }
    }
}

impl fmt::Display for OffsetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Distance { distance } => write!(f, "an offset of {distance} is not finite"),
            Self::Accuracy { within, rounding } => write!(
                f,
                "an accuracy of {within} is not a positive length above the form's rounding {rounding}"
            ),
            Self::Direction { at } => {
                write!(
                    f,
                    "the tangent at {at} is along the normal: no offset direction"
                )
            }
            Self::Kink { at, jump } => {
                write!(f, "the offset jumps by {jump} at the tangent break {at}")
            }
            Self::Fit(e) => e.fmt(f),
            Self::Hermite(r) => write!(f, "the offset has no quintic fit: {}", r.name()),
            Self::NotPlanar { off } => {
                write!(f, "the curve stands {off} off a plane square to the normal")
            }
            Self::NotWithin { ended, bound } => {
                write!(f, "the offset's fit reached {bound}: {ended}")
            }
        }
    }
}

impl std::error::Error for OffsetError {}

/// The offset of a NURBS form, `F + d (F' x n) / |F' x n|`, as the fit's source.
struct Offsetting<'a> {
    form: &'a NurbsCurve<3>,
    normal: [f64; 3],
    distance: f64,
}

impl Offsetting<'_> {
    /// The offset at `t` over any scalar: an enclosure over an interval, a jet over a jet.
    fn at<T: Trig>(&self, t: T) -> [T; 3] {
        let (p, [d]) = self.form.jet_over::<T, 1>(t, Approach::Above);
        let n = self.normal.map(T::lift);
        let b = [
            d[1] * n[2] - d[2] * n[1],
            d[2] * n[0] - d[0] * n[2],
            d[0] * n[1] - d[1] * n[0],
        ];
        let len = (b[0] * b[0] + b[1] * b[1] + b[2] * b[2]).sqrt();
        let k = T::lift(self.distance) / len;
        [p[0] + b[0] * k, p[1] + b[1] * k, p[2] + b[2] * k]
    }

    /// The offset's direction of travel at `t`, from its jet: `None` where it is not finite
    /// or zero.
    fn direction(&self, t: f64) -> Option<[f64; 3]> {
        let jet = self.at(Jet2::variable(Ivl::from(t)));
        let d = jet.map(|c| c.d1.mid());
        let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        (len.is_finite() && len > 0.0).then_some(d)
    }

    /// The sideways unit direction at `u` on the side `side`, in `f64`.
    fn sideways(&self, u: f64, side: Approach) -> Option<Vec3> {
        let (_, [d]) = self.form.jet::<1>(u, side).ok()?;
        let b = Vec3::new(d[0], d[1], d[2]).cross(Vec3::new(
            self.normal[0],
            self.normal[1],
            self.normal[2],
        ));
        b.normalized().map(UnitVec3::as_vec)
    }
}

/// The two unit axes `[ex, ey]` of a plane square to `normal`, `ey = n x ex`, so the right of
/// a direction `(x', y')` in them, seen from `normal`, is `(y', -x')`: `ex` the world axis
/// least along the normal made square to it. [`OffsetMethod::Hermite`] works in them; so does
/// a drafted wall ruled between such offsets (`scx-surface`). `None` where `ex` has no
/// direction (a normal not finite).
#[must_use]
pub fn plane_axes(normal: UnitVec3) -> Option<[Vec3; 2]> {
    let n = normal.as_vec();
    let axis = if n.x.abs() <= n.y.abs() && n.x.abs() <= n.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if n.y.abs() <= n.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let ex = n.cross(axis).cross(n).normalized()?.as_vec();
    Some([ex, n.cross(ex)])
}

impl CurveFn<3> for Offsetting<'_> {
    fn domain(&self) -> Extent1d {
        self.form.domain()
    }

    fn breaks(&self) -> &[f64] {
        self.form.knots()
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        self.at(t)
    }
}

impl Curve {
    /// The curve over `over` offset by `distance` in the plane of `normal`, to its right seen
    /// from the normal (module docs), within `within` of the exact offset at every parameter.
    ///
    /// # Errors
    ///
    /// [`CurveError::Offset`] for a distance not finite, an accuracy not above the form's
    /// rounding, a tangent along the normal, a kink the offset jumps at, the fit's failures
    /// and a fit not proved within the accuracy; [`CurveError::Exhausted`] and
    /// [`CurveError::Stopped`] from the fit's search; those of [`Curve::nurbs_form`] and the
    /// kinds' constructors.
    pub fn planar_offset(
        &self,
        over: Extent1d,
        normal: UnitVec3,
        distance: f64,
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> crate::Result<PlanarOffset> {
        if !distance.is_finite() {
            return Err(OffsetError::Distance { distance }.into());
        }
        if !(within.is_finite() && within > 0.0) {
            return Err(OffsetError::Accuracy {
                within,
                rounding: 0.0,
            }
            .into());
        }
        let n = normal.as_vec();
        let same = |curve: Curve, bound: f64| PlanarOffset {
            curve,
            over,
            map: FormMap::Same,
            bound,
            owed: None,
        };
        match self {
            Self::Line(l) => {
                let side = l
                    .direction()
                    .cross(n)
                    .normalized()
                    .ok_or_else(|| OffsetError::Direction { at: over.min() })?
                    .as_vec();
                let moved = side * distance;
                let line = Line::new(l.origin() + moved, l.direction())?;
                let o = l.origin();
                let size = o.x.abs().max(o.y.abs()).max(o.z.abs()) + distance.abs();
                Ok(same(line.into(), gamma(3) * size))
            }
            Self::Circle(c) => {
                if let Some(offset) = circle_offset(c, n, distance, within)? {
                    return Ok(same(offset.0.into(), offset.1));
                }
                self.fitted_offset(over, n, distance, within, budget, stop)
            }
            _ => self.fitted_offset(over, n, distance, within, budget, stop),
        }
    }

    /// [`Curve::planar_offset`] by the method `method` ([`OffsetMethod`]); the default method
    /// is [`Curve::planar_offset`] itself.
    ///
    /// # Errors
    ///
    /// Those of [`Curve::planar_offset`]; for [`OffsetMethod::Hermite`] also
    /// [`OffsetError::Hermite`] (a form not polynomial, an offset that folds, too many spans,
    /// a fit not proved) and [`OffsetError::NotPlanar`].
    pub fn planar_offset_by(
        &self,
        over: Extent1d,
        normal: UnitVec3,
        distance: f64,
        within: f64,
        method: OffsetMethod,
        budget: &mut Budget,
        stop: &Stop,
    ) -> crate::Result<PlanarOffset> {
        match method {
            OffsetMethod::Fit => self.planar_offset(over, normal, distance, within, budget, stop),
            OffsetMethod::Hermite => self.hermite_offset(over, normal, distance, within, budget),
        }
    }

    /// [`OffsetMethod::Hermite`]: the polynomial NURBS form read in the plane's coordinates
    /// `(ex, ey)` (`ey = n x ex`, so the right of `C'` seen from `n` is `(y', -x')`), fitted
    /// there ([`hermite::fit_offset`]) and set back at the form's height. The bound adds the
    /// form's rounding (as the default route), the frame's two dot products and the lift
    /// back (`gamma(6)` of the reach), and how far the form's control points stand off its
    /// first point's plane (the exact offset point keeps the curve point's height; the fit
    /// is set at one height). That spread must be within the rounding, else
    /// [`OffsetError::NotPlanar`].
    fn hermite_offset(
        &self,
        over: Extent1d,
        normal: UnitVec3,
        distance: f64,
        within: f64,
        budget: &mut Budget,
    ) -> crate::Result<PlanarOffset> {
        if !distance.is_finite() || distance == 0.0 {
            return Err(OffsetError::Distance { distance }.into());
        }
        let form = self.nurbs_form(over)?;
        let curve = form.curve.as_ref();
        if curve.weights().is_some() {
            return Err(OffsetError::Hermite(hermite::Refusal::Profile).into());
        }
        let n = normal.as_vec();
        let pts = curve.points();
        let reach = pts.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs())) + distance.abs();
        let rounding = point_rounding(curve.degree(), reach) + gamma(6) * reach;
        let aim_within = within - rounding;
        if !(within.is_finite() && aim_within > 0.0) {
            return Err(OffsetError::Accuracy { within, rounding }.into());
        }
        let o = pts
            .first()
            .map(|&[x, y, z]| Vec3::new(x, y, z))
            .ok_or(OffsetError::Hermite(hermite::Refusal::Profile))?;
        let [ex, ey] =
            plane_axes(normal).ok_or_else(|| OffsetError::Direction { at: over.min() })?;
        let mut off = 0.0_f64;
        let flat: Vec<[f64; 2]> = pts
            .iter()
            .map(|&[x, y, z]| {
                let r = Vec3::new(x, y, z) - o;
                off = off.max(r.dot(n).abs());
                [r.dot(ex), r.dot(ey)]
            })
            .collect();
        if off > rounding {
            return Err(OffsetError::NotPlanar { off }.into());
        }
        let plane = NurbsCurve::new(curve.knot_vector().clone(), flat, None)?;
        let pieces =
            hermite::pieces(&plane).ok_or(OffsetError::Hermite(hermite::Refusal::Profile))?;
        let fit =
            hermite::fit_offset(&pieces, distance, aim_within, budget).map_err(|e| match e {
                hermite::NoFit::Refused(r) => CurveError::from(OffsetError::Hermite(r)),
                hermite::NoFit::Exhausted(x) => CurveError::Exhausted(x),
            })?;
        let lifted: Vec<[f64; 3]> = fit
            .curve
            .points()
            .iter()
            .map(|&[x, y]| {
                let q = o + ex * x + ey * y;
                [q.x, q.y, q.z]
            })
            .collect();
        let lifted = NurbsCurve::new(fit.curve.knot_vector().clone(), lifted, None)?;
        Ok(PlanarOffset {
            curve: Curve::Nurbs(Arc::new(lifted)),
            over: curve.domain(),
            map: form.map,
            bound: fit.bound + rounding + off,
            owed: fit.retried.then_some(Owed::PinRetry),
        })
    }

    /// The offset of the curve's NURBS form, fitted (module docs).
    fn fitted_offset(
        &self,
        over: Extent1d,
        n: Vec3,
        distance: f64,
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> crate::Result<PlanarOffset> {
        let form = self.nurbs_form(over)?;
        let curve = form.curve.as_ref();
        let size = curve
            .points()
            .iter()
            .flatten()
            .fold(0.0_f64, |m, v| m.max(v.abs()));
        let rounding = point_rounding(curve.degree(), size + distance.abs());
        let aim_within = within - rounding;
        if aim_within.is_nan() || aim_within <= 0.0 {
            return Err(OffsetError::Accuracy { within, rounding }.into());
        }
        let source = Offsetting {
            form: curve,
            normal: [n.x, n.y, n.z],
            distance,
        };
        let domain = curve.domain();
        let p = curve.degree();
        let mut interior: Vec<f64> = curve
            .knots()
            .iter()
            .copied()
            .filter(|&u| domain.min() < u && u < domain.max())
            .collect();
        interior.dedup();
        for u in interior {
            if curve.knot_vector().multiplicity(u) < p {
                continue;
            }
            let (Some(a), Some(b)) = (
                source.sideways(u, Approach::Below),
                source.sideways(u, Approach::Above),
            ) else {
                return Err(OffsetError::Direction {
                    at: form.map.from_form(u),
                }
                .into());
            };
            let jump = (a - b).length() * distance.abs();
            if jump > aim_within {
                return Err(OffsetError::Kink { at: u, jump }.into());
            }
        }
        let held = |t: f64| {
            source.direction(t).ok_or_else(|| OffsetError::Direction {
                at: form.map.from_form(t),
            })
        };
        let aim = FitAim {
            within: aim_within,
            degree: 3,
            start: Some(held(domain.min())?),
            end: Some(held(domain.max())?),
        };
        let fitted = fit_within(&source, &aim, budget, stop).map_err(|e| match e {
            FitError::Exhausted(x) => CurveError::Exhausted(x),
            FitError::Stopped(_) => CurveError::Stopped,
            e => OffsetError::Fit(e).into(),
        })?;
        if fitted.ended != Ended::Within || fitted.bound.is_nan() || fitted.bound > aim_within {
            return Err(OffsetError::NotWithin {
                ended: fitted.ended,
                bound: fitted.bound,
            }
            .into());
        }
        Ok(PlanarOffset {
            curve: Curve::Nurbs(Arc::new(fitted.curve)),
            over: domain,
            map: form.map,
            bound: fitted.bound + rounding,
            owed: None,
        })
    }
}

/// The circle `c` offset by `d` sideways of `n`, and its bound, where the circle answers
/// within `within` (module docs); `None` where it must be fitted.
fn circle_offset(c: &Circle, n: Vec3, d: f64, within: f64) -> crate::Result<Option<(Circle, f64)>> {
    let axis = c.frame().z().as_vec() * c.sense().sign();
    let (toward, s) = if axis.dot(n) >= 0.0 {
        (axis, 1.0)
    } else {
        (axis * -1.0, -1.0)
    };
    // `|n - toward|` is the chord `2 sin(phi / 2)` of the angle between them.
    let turn = d.abs() * (n - toward).length();
    let r = c.radius().mm() + s * d;
    let bound = (turn + r.abs() * f64::EPSILON) * (1.0 + gamma(8));
    if bound.is_nan() || bound > within {
        return Ok(None);
    }
    let frame = c.frame();
    let frame = if r < 0.0 {
        Frame::new(
            frame.origin(),
            frame.z().as_vec(),
            frame.x().as_vec() * -1.0,
        )
        .ok_or(CurveError::Degenerate(crate::Degenerate::Plane))?
    } else {
        *frame
    };
    Ok(Some((
        Circle::new(frame, Length::from_mm(r.abs()), c.sense())?,
        bound,
    )))
}
