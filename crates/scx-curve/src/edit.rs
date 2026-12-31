// Written for solidcorex. Apache-2.0.
//! Edits by value (04, 11-27): [`Curve::restrict`], [`Curve::reversed`] and
//! [`Curve::transformed`], with [`Curve2`]'s `restrict`, `reversed` and
//! `reparametrized` (research 63 §3.9).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `Trim` and `Copy` of a bounded line or a conic arc | none: a line and a conic carry no extent (an edge holds its interval), so a restriction is the curve itself |
//! | `Trim` and `Copy` of a NURBS curve | [`Curve::restrict`]: [`NurbsCurve::split`] at each end inside the domain |
//! | `ReverseParameterization`: a bounded line's `a + b - t`, a conic's y axis flipped and its angles mirrored, a NURBS curve's knots reflected about the domain | [`Curve::reversed`]: `C'(t) = C(-t)` for every kind, exact |
//! | `Transform`, a conic under a uniform scale only | [`Curve::transformed`]: any affine map, a circle to an ellipse where it is not a similarity, with the parameter's [`ParamShift`] (a parabola's also stretched) |
//!
//! The plane curves have no `transformed`: there is no plane affine map in `scx-num`, and
//! a body's transform keeps its pcurves (63 D14).

use std::sync::Arc;

use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};

use crate::angle_line::{AngleLine2, AngleWave2};
use crate::curve::{Curve, Curve2};
use crate::error::{CurveError, Degenerate, Part};
use crate::line::Line2;
use crate::straight_stop;

/// How a transformed curve's parameter relates to the original's: the image of the point
/// at `t` is at `(t + by) / stretch` on the image.
///
/// The identity for every kind but a conic under a map that is not a similarity, whose
/// image is placed on its principal axes, so its parameter starts elsewhere (63 §3.2): an
/// ellipse's angle and a hyperbola's parameter shift (`stretch` one), and a parabola's
/// parameter also stretches, its vertex moving (63 §3.12). An edge's interval moves with
/// it ([`ParamShift::extent`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ParamShift {
    by: f64,
    stretch: f64,
}

impl Default for ParamShift {
    fn default() -> Self {
        Self::NONE
    }
}

impl ParamShift {
    /// No shift.
    pub const NONE: Self = Self {
        by: 0.0,
        stretch: 1.0,
    };

    pub(crate) const fn new(by: f64) -> Self {
        Self { by, stretch: 1.0 }
    }

    /// `(t + by) / stretch`, `stretch` positive and finite.
    pub(crate) const fn affine(by: f64, stretch: f64) -> Self {
        Self { by, stretch }
    }

    /// The amount added to the parameter.
    #[must_use]
    pub const fn by(self) -> f64 {
        self.by
    }

    /// What the shifted parameter is divided by: one but for a parabola's image.
    #[must_use]
    pub const fn stretch(self) -> f64 {
        self.stretch
    }

    /// The image's parameter of the point at `t`: `(t + by) / stretch`, rounded once where
    /// `stretch` is one (the division is then exact) and twice otherwise.
    #[must_use]
    pub fn apply(self, t: f64) -> f64 {
        (t + self.by) / self.stretch
    }

    /// An interval on the original moved onto the image (the map is increasing); `None`
    /// where an end overflows.
    #[must_use]
    pub fn extent(self, e: Extent1d) -> Option<Extent1d> {
        Extent1d::new(self.apply(e.min()), self.apply(e.max()))
    }

    /// `(t + by) / stretch`, `None` unless `by` is finite and `stretch` positive and finite:
    /// a shift read back from a record.
    #[must_use]
    pub fn try_affine(by: f64, stretch: f64) -> Option<Self> {
        (by.is_finite() && stretch.is_finite() && stretch > 0.0).then_some(Self { by, stretch })
    }

    /// The original's parameter of the image's `s`: `s stretch - by`, the inverse of
    /// [`Self::apply`] to a rounding or two (exact for [`Self::NONE`]).
    #[must_use]
    pub fn unapply(self, s: f64) -> f64 {
        s * self.stretch - self.by
    }

    /// This shift and then `next`: `((t + by) / stretch + next.by) / next.stretch`, as one
    /// shift (`by + stretch next.by` over `stretch next.stretch`); `next` itself after
    /// [`Self::NONE`]. `None` where the sum or product overflows.
    #[must_use]
    pub fn then(self, next: Self) -> Option<Self> {
        Self::try_affine(
            self.by + self.stretch * next.by,
            self.stretch * next.stretch,
        )
    }

    /// A domain on the original moved onto the image: each end by [`Self::apply`], a period
    /// divided by `stretch`. `None` where a moved end or period is not finite.
    #[must_use]
    pub fn domain(self, d: ParamDomain) -> Option<ParamDomain> {
        match d {
            ParamDomain::Periodic { period, base, .. } => {
                ParamDomain::periodic(period / self.stretch, self.apply(base))
            }
            ParamDomain::Bounded(e) => self.extent(e).map(ParamDomain::Bounded),
            ParamDomain::AtLeast { from, .. } => ParamDomain::at_least(self.apply(from)),
            ParamDomain::AtMost { to, .. } => ParamDomain::at_most(self.apply(to)),
            ParamDomain::Unbounded => Some(ParamDomain::Unbounded),
        }
    }
}

/// The NURBS curve over `e`, split at each end of `e` inside its domain: the same
/// parameter, the curve's own [`NurbsCurve::trimmed`].
fn restrict_nurbs<const N: usize>(
    c: &Arc<NurbsCurve<N>>,
    e: Extent1d,
) -> crate::Result<Arc<NurbsCurve<N>>> {
    let domain = c.domain();
    if e.min() < domain.min() || e.max() > domain.max() {
        return Err(CurveError::OutsideDomain { extent: e, domain });
    }
    if e.min() == e.max() {
        return Err(CurveError::Degenerate(Degenerate::Extent { at: e.min() }));
    }
    if e == domain {
        return Ok(Arc::clone(c));
    }
    Ok(Arc::new(c.trimmed(e)?))
}

/// The NURBS curve mapped by `a`: each control point mapped, the knots and weights kept,
/// which is the image exactly up to one rounding of each point (a NURBS curve is an
/// affine combination of its points).
///
/// Each control point is rounded on its own. An end where the curve stops along a straight line
/// is put back on one ([`straight_stop`], row `PF6632`); with the image, how far that moved any
/// point of it at its parameter.
fn transform_nurbs(c: &NurbsCurve<3>, a: &Affine) -> crate::Result<(NurbsCurve<3>, f64)> {
    if !a.is_finite() {
        return Err(CurveError::NotFinite(Part::Map));
    }
    let mut points: Vec<[f64; 3]> = c
        .points()
        .iter()
        .map(|&p| a.apply(Point3::from(p)).to_array())
        .collect();
    let moved = straight_stop::restore(c, &mut points, a);
    let weights = c.weights().map(<[f64]>::to_vec);
    Ok((
        NurbsCurve::new(c.knot_vector().clone(), points, weights)?,
        moved,
    ))
}

impl Curve {
    /// The one piece a spline is on `[a, b]`, its parameter counted from `a`
    /// ([`NurbsCurve::piece_from`]); `None` for any other kind.
    #[must_use]
    pub fn piece_from(&self, a: f64, b: f64) -> Option<Self> {
        match self {
            Self::Nurbs(n) => Some(Self::Nurbs(Arc::new(n.piece_from(a, b)?))),
            _ => None,
        }
    }

    /// The curve over `e`, on the same parameter.
    ///
    /// A line and a conic carry no extent (an edge holds its interval, 63 §3.2), so they
    /// come back unchanged for any `e`. A NURBS curve is split at each end of `e` inside
    /// its domain; `e` equal to the domain gives the same `Arc`.
    ///
    /// # Errors
    ///
    /// For a NURBS curve: [`CurveError::OutsideDomain`] where `e` reaches past the domain,
    /// [`Degenerate::Extent`] for an `e` of no length, and the split's own cause
    /// ([`CurveError::Nurbs`]).
    pub fn restrict(&self, e: Extent1d) -> crate::Result<Self> {
        match self {
            Self::Line(_)
            | Self::Circle(_)
            | Self::Ellipse(_)
            | Self::Parabola(_)
            | Self::Hyperbola(_) => Ok(self.clone()),
            Self::Nurbs(n) => restrict_nurbs(n, e).map(Self::Nurbs),
        }
    }

    /// The same curve run the other way, `C'(t) = C(-t)`, for every kind: a line's
    /// direction negated, a conic's sense reversed, a NURBS curve's knots negated
    /// ([`NurbsCurve::reversed`]). Total; an analytic kind's point has the original's bits,
    /// and a domain `[a, b]` becomes `[-b, -a]`, so an edge's interval is negated exactly.
    #[must_use]
    pub fn reversed(&self) -> Self {
        match self {
            Self::Line(l) => Self::Line(l.reversed()),
            Self::Circle(c) => Self::Circle(c.reversed()),
            Self::Ellipse(e) => Self::Ellipse(e.reversed()),
            Self::Parabola(c) => Self::Parabola(c.reversed()),
            Self::Hyperbola(c) => Self::Hyperbola(c.reversed()),
            Self::Nurbs(n) => Self::Nurbs(Arc::new(n.reversed())),
        }
    }

    /// The image under `a`, and the shift of its parameter: with `(c, s)` the result,
    /// `c.point(s.apply(t))` is `a(self.point(t))` up to rounding.
    ///
    /// A line maps to a line ([`Line::transformed`](crate::Line::transformed)), a NURBS
    /// curve to a NURBS curve (its control points mapped), both with no shift. A circle
    /// maps to a circle under a similarity on its plane and to an ellipse otherwise
    /// ([`Circle::transformed`](crate::Circle::transformed)), an ellipse to an ellipse, a
    /// parabola to a parabola and a hyperbola to a hyperbola (their parameter shifted, and
    /// a parabola's stretched, where the map is not a similarity); these are exact images,
    /// so no kind becomes NURBS (63 §3.2).
    ///
    /// # Errors
    ///
    /// [`CurveError::NotFinite`] for a map that is not finite or an image that overflows,
    /// a degenerate size or [`Degenerate::Plane`] where `a` flattens the curve, and a NURBS
    /// curve's cause for its mapped points ([`CurveError::Nurbs`]).
    pub fn transformed(&self, a: &Affine) -> crate::Result<(Self, ParamShift)> {
        match self {
            Self::Line(l) => Ok((l.transformed(a)?.into(), ParamShift::NONE)),
            Self::Circle(c) => c.transformed(a),
            Self::Ellipse(e) => e.transformed(a).map(|(e, s)| (e.into(), s)),
            Self::Parabola(c) => c.transformed(a).map(|(c, s)| (c.into(), s)),
            Self::Hyperbola(c) => c.transformed(a).map(|(c, s)| (c.into(), s)),
            Self::Nurbs(n) => Ok((transform_nurbs(n, a)?.0.into(), ParamShift::NONE)),
        }
    }

    /// [`transformed`](Self::transformed), with how far the image was moved past the map's own
    /// rounding of each control point (mm, any point at its parameter): more than 0 only for a
    /// NURBS curve that stops at an end along a straight line, whose control points there are
    /// put back on one line (row `PF6632`).
    ///
    /// # Errors
    ///
    /// As [`transformed`](Self::transformed).
    pub fn transformed_within(&self, a: &Affine) -> crate::Result<(Self, ParamShift, f64)> {
        if let Self::Nurbs(n) = self {
            let (image, moved) = transform_nurbs(n, a)?;
            return Ok((image.into(), ParamShift::NONE, moved));
        }
        self.transformed(a).map(|(c, s)| (c, s, 0.0))
    }
}

impl Curve2 {
    /// The curve over `e`, as [`Curve::restrict`].
    ///
    /// # Errors
    ///
    /// As [`Curve::restrict`].
    pub fn restrict(&self, e: Extent1d) -> crate::Result<Self> {
        match self {
            Self::Line(_)
            | Self::Circle(_)
            | Self::Ellipse(_)
            | Self::Parabola(_)
            | Self::Hyperbola(_) => Ok(self.clone()),
            Self::Nurbs(n) => restrict_nurbs(n, e).map(Self::Nurbs),
            Self::AngleLine(a) => restrict_angle(self, a.domain(), e),
            Self::AngleWave(a) => restrict_angle(self, a.domain(), e),
            Self::BoostLine(a) => restrict_angle(self, a.domain(), e),
            Self::OnChart(a) => Ok(Self::OnChart(Arc::new(a.restrict(e)?))),
        }
    }

    /// The same curve run the other way, `C'(t) = C(-t)`, as [`Curve::reversed`].
    #[must_use]
    pub fn reversed(&self) -> Self {
        match self {
            Self::AngleLine(a) => Self::AngleLine(a.reversed()),
            Self::AngleWave(a) => Self::AngleWave(a.reversed()),
            Self::BoostLine(a) => Self::BoostLine(a.reversed()),
            Self::OnChart(a) => Self::OnChart(Arc::new(a.reversed())),
            Self::Line(l) => Self::Line(l.reversed()),
            Self::Circle(c) => Self::Circle(c.reversed()),
            Self::Ellipse(e) => Self::Ellipse(e.reversed()),
            Self::Parabola(c) => Self::Parabola(c.reversed()),
            Self::Hyperbola(c) => Self::Hyperbola(c.reversed()),
            Self::Nurbs(n) => Self::Nurbs(Arc::new(n.reversed())),
        }
    }

    /// The one piece a spline is on `[a, b]`, its parameter counted from `a`
    /// ([`NurbsCurve::piece_from`], [`OnChart::piece_from`](crate::OnChart::piece_from)); `None` for any other kind.
    #[must_use]
    pub fn piece_from(&self, a: f64, b: f64) -> Option<Self> {
        match self {
            Self::Nurbs(n) => Some(Self::Nurbs(Arc::new(n.piece_from(a, b)?))),
            Self::OnChart(o) => o.piece_from(a, b).map(Self::from),
            _ => None,
        }
    }

    /// The same curve on the shifted parameter: `p'(t') = p(stretch t' - by)`, where the new
    /// parameter is `t' = (t + by) / stretch` ([`ParamShift`]). Exact up to the rounding of
    /// the new coefficients for a line (any stretch), an angle line, angle wave or boost line
    /// (stretch one: their angle runs at unit rate), a NURBS curve (its knots moved, where
    /// none two distinct meet) and an `OnChart` (its shift composed); `None` for any other
    /// kind or case.
    #[must_use]
    pub fn reparametrized(&self, shift: ParamShift) -> Option<Self> {
        let (by, k) = (shift.by, shift.stretch);
        match self {
            Self::Line(l) => {
                let d = l.direction();
                Line2::new(l.origin() - d * by, d * k).ok().map(Self::Line)
            }
            // A single arc's line keeps its middle's parameter, which only `on_arc` takes;
            // its other coordinate is constant.
            Self::AngleLine(l) if k == 1.0 && l.arcs().is_mobius() => AngleLine2::on_arc(
                l.arcs(),
                l.offset(),
                l.axis(),
                l.start() - l.sense().sign() * by,
                l.sense(),
                l.other(),
            )
            .ok()
            .map(Self::AngleLine),
            Self::AngleLine(l) if k == 1.0 => AngleLine2::new(
                l.arcs(),
                l.axis(),
                l.start() - l.sense().sign() * by,
                l.sense(),
                l.other() - l.rate() * by,
                l.rate(),
            )
            .ok()
            .map(Self::AngleLine),
            Self::AngleWave(w) if k == 1.0 => {
                // `c cos(t' - b) + d sin(t' - b)` in `cos t'` and `sin t'`.
                let (c, d) = w.amplitudes();
                let (cb, sb) = (fmath::cos(by), fmath::sin(by));
                AngleWave2::new(
                    w.arcs(),
                    w.start() - w.sense().sign() * by,
                    w.sense(),
                    w.mean(),
                    c * cb - d * sb,
                    c * sb + d * cb,
                )
                .ok()
                .map(Self::AngleWave)
            }
            Self::BoostLine(l) if k == 1.0 => {
                let s = l.shifted(by);
                (s.start().is_finite() && s.other().is_finite()).then_some(Self::BoostLine(s))
            }
            Self::OnChart(o) => o.reparametrized(shift).ok().map(Self::from),
            Self::Nurbs(n) => shifted_nurbs(n, shift).map(|c| Self::Nurbs(Arc::new(c))),
            _ => None,
        }
    }
}

/// `c` on the parameter `shift` maps to: its knots moved, `None` where two distinct knots
/// would meet or the curve is not made again.
#[must_use]
pub fn shifted_nurbs<const D: usize>(
    c: &NurbsCurve<D>,
    shift: ParamShift,
) -> Option<NurbsCurve<D>> {
    let knots: Vec<f64> = c.knots().iter().map(|&t| shift.apply(t)).collect();
    let kept = c
        .knots()
        .windows(2)
        .zip(knots.windows(2))
        .all(|(a, b)| matches!((a, b), ([a0, a1], [b0, b1]) if (a0 < a1) == (b0 < b1)));
    if !kept {
        return None;
    }
    let kv = KnotVector::new(c.knot_vector().degree(), knots).ok()?;
    NurbsCurve::new(kv, c.points().to_vec(), c.weights().map(<[f64]>::to_vec)).ok()
}

/// The pin's sample count for an edge's length in its heal (`approximate_length(.., 5, ..)`).
const LENGTH_STEPS: u32 = 5;

/// The change of parameter that puts `c` over `interval` onto `[0, max(length, 1)]`, where
/// `interval` is shorter than half that (the pin's heal edit 14.1b,
/// `try_reparameterize_edge_cusp`): test 14 of the curve check reads the radius against the
/// control box over the parameter length (the pin's `bounded_scale`), so a long curve on a
/// short parameter fails it for a shape that is fine. The same rule for a maker writing an
/// edge (a loft's rows, PF3602) and for the heal mending one (`scx-repair`'s cusps).
///
/// The length is the pin's: the polygon through [`LENGTH_STEPS`] equal steps of the
/// parameter, a choice of scale, not a certificate. `None` where the interval is long enough
/// already, or the length is not read.
#[must_use]
pub fn length_shift<const D: usize>(c: &NurbsCurve<D>, interval: Extent1d) -> Option<ParamShift> {
    let (a, b) = (interval.min(), interval.max());
    let mut at = Vec::new();
    for i in 0..=LENGTH_STEPS {
        let t = a + (b - a) * f64::from(i) / f64::from(LENGTH_STEPS);
        let side = if i == LENGTH_STEPS {
            scx_nurbs::Approach::Below
        } else {
            scx_nurbs::Approach::Above
        };
        at.push(c.point(t, side).ok()?);
    }
    let len: f64 = at
        .windows(2)
        .map(|w| match w {
            [p, q] => p
                .iter()
                .zip(q)
                .map(|(x, y)| (y - x) * (y - x))
                .sum::<f64>()
                .sqrt(),
            _ => 0.0,
        })
        .sum();
    if !(len.is_finite() && len > 0.0) {
        return None;
    }
    let target = len.max(1.0);
    if interval.length() >= 0.5 * target {
        return None;
    }
    // t' = (t - lo) / ((hi - lo) / target)
    ParamShift::try_affine(-a, interval.length() / target)
}

/// An angle kind over `e`: itself (its form holds for every `t`), unless `e` reaches past
/// a half turn's domain.
fn restrict_angle(c: &Curve2, domain: ParamDomain, e: Extent1d) -> crate::Result<Curve2> {
    match domain {
        ParamDomain::Bounded(domain) if e.min() < domain.min() || e.max() > domain.max() => {
            Err(CurveError::OutsideDomain { extent: e, domain })
        }
        _ => Ok(c.clone()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::tests::{bits2, bits3, curves, curves2, params};
    use crate::{Circle, Ellipse, Line};
    use scx_base::hash::Rng;
    use scx_num::frame::{Frame, Sense};
    use scx_num::jet::CurveJet;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::Approach;

    const EPS: f64 = f64::EPSILON;

    const SIDES: [(Approach, Approach); 2] = [
        (Approach::Above, Approach::Below),
        (Approach::Below, Approach::Above),
    ];

    /// `x == y`, or both NaN (a derivative's zero keeps no sign here: `-0` is `0`).
    fn same(x: f64, y: f64) -> bool {
        x == y || (x.is_nan() && y.is_nan())
    }

    fn max_abs(v: [f64; 3]) -> f64 {
        v.iter().fold(0.0_f64, |m, x| m.max(x.abs()))
    }

    fn near3(got: Vec3, want: Vec3, scale: f64, rel: f64) -> bool {
        max_abs((got - want).to_array()) <= rel * scale
    }

    fn analytic(c: &Curve) -> bool {
        !matches!(c, Curve::Nurbs(_))
    }

    /// A single arc's angle line on a shifted parameter keeps its arc and its middle's
    /// parameter: the same points, `t` moved by the shift (PF2028; a rebuild through
    /// `AngleLine2::new` refused it).
    #[test]
    fn a_single_arc_line_is_reparametrized() {
        let one = crate::arcs::Arcs::mobius(1.4).unwrap();
        for axis in [crate::AngleAxis::U, crate::AngleAxis::V] {
            for sense in [Sense::Forward, Sense::Reversed] {
                let l = AngleLine2::on_arc(one, 0.7, axis, -0.3, sense, 2.5).unwrap();
                let c = Curve2::AngleLine(l);
                let by = 0.25;
                let r = c.reparametrized(ParamShift::new(by)).unwrap();
                for t in [-0.5, -0.1, 0.0, 0.2, 0.6] {
                    let (p, q) = (c.point(t), r.point(t + by));
                    assert!(
                        (p - q).length() <= 4.0 * EPS,
                        "{axis:?} {sense:?} {t}: {p:?} {q:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn boost_line_reparametrized_rejects_non_finite_overflow() {
        let boosts = crate::boost_line::Boosts::new(-1.0, 1.0, 2).unwrap();
        let start_big = crate::boost_line::BoostLine2::new(
            boosts,
            crate::AngleAxis::U,
            -1e308,
            Sense::Forward,
            0.0,
            1.0,
        )
        .unwrap();
        assert_eq!(
            Curve2::BoostLine(start_big).reparametrized(ParamShift::new(1e308)),
            None
        );
        let other_big = crate::boost_line::BoostLine2::new(
            boosts,
            crate::AngleAxis::V,
            0.0,
            Sense::Forward,
            1e308,
            1e10,
        )
        .unwrap();
        assert_eq!(
            Curve2::BoostLine(other_big).reparametrized(ParamShift::new(-1e300)),
            None
        );
    }

    #[test]
    fn reparametrized_matches_points_and_derivatives_across_all_curve2_kinds() {
        use crate::angle_line::AngleAxis;
        use crate::arcs::Arcs;
        use crate::boost_line::{BoostLine2, Boosts};
        use crate::chart::{Chart, ChartKind, OnChart};
        use scx_num::vector2d::{Point2, Vec2};

        let check_jet = |c: &Curve2, r: &Curve2, shift: ParamShift, ts: &[f64], tol: f64| {
            for &t in ts {
                let s = shift.apply(t);
                let j = c.jet::<1>(t, Approach::Above);
                let k = r.jet::<1>(s, Approach::Above);
                let dp = (k.point - j.point).length();
                let dd = (k.d[0] - j.d[0] * shift.stretch()).length();
                assert!(
                    dp <= tol && dd <= tol,
                    "t={t} s={s}: dp={dp} dd={dd}\n  orig={j:?}\n  new ={k:?}"
                );
            }
        };

        // 1. Line2: arbitrary affine shift + overflow / underflow refusal
        let line = Curve2::Line(Line2::new(Point2::new(1.5, -2.0), Vec2::new(3.0, -4.0)).unwrap());
        let affine = ParamShift::try_affine(1.75, 2.5).unwrap();
        let line_r = line.reparametrized(affine).unwrap();
        check_jet(&line, &line_r, affine, &[-2.0, 0.0, 0.5, 3.25], 1e-12);
        assert_eq!(line.reparametrized(ParamShift::new(1e308)), None);
        let unit_dir = Curve2::Line(Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap());
        assert_eq!(
            unit_dir.reparametrized(ParamShift::try_affine(0.0, 1e-20).unwrap()),
            None
        );

        // 2. AngleLine2 (quarter arcs): both axes & senses, non-zero rate; k != 1 & overflow -> None
        let arcs = Arcs::turn(2.0 * core::f64::consts::PI);
        for axis in [AngleAxis::U, AngleAxis::V] {
            for sense in [Sense::Forward, Sense::Reversed] {
                let l = AngleLine2::new(arcs, axis, 0.4, sense, -1.2, 0.75).unwrap();
                let c = Curve2::AngleLine(l);
                let sh = ParamShift::new(0.6);
                let r = c.reparametrized(sh).unwrap();
                check_jet(&c, &r, sh, &[-1.2, -0.3, 0.0, 0.8, 2.1], 1e-12);
                assert_eq!(c.reparametrized(affine), None);
            }
        }
        let big_angle =
            AngleLine2::new(arcs, AngleAxis::U, -1e308, Sense::Forward, 0.0, 0.0).unwrap();
        assert_eq!(
            Curve2::AngleLine(big_angle).reparametrized(ParamShift::new(1e308)),
            None
        );

        // 3. Single-arc Mobius AngleLine2: k != 1 and overflow -> None
        let mob = Arcs::mobius(1.4).unwrap();
        let mob_l = AngleLine2::on_arc(mob, 0.7, AngleAxis::U, -0.3, Sense::Forward, 2.5).unwrap();
        assert_eq!(Curve2::AngleLine(mob_l).reparametrized(affine), None);
        let mob_big =
            AngleLine2::on_arc(mob, 0.7, AngleAxis::U, -1e308, Sense::Forward, 2.5).unwrap();
        assert_eq!(
            Curve2::AngleLine(mob_big).reparametrized(ParamShift::new(1e308)),
            None
        );

        // 4. AngleWave2: both senses, positive & negative shifts; k != 1 & overflow -> None
        for sense in [Sense::Forward, Sense::Reversed] {
            let w = AngleWave2::new(arcs, 0.3, sense, 1.5, 2.2, -0.9).unwrap();
            let c = Curve2::AngleWave(w);
            for by in [0.7, -1.1] {
                let sh = ParamShift::new(by);
                let r = c.reparametrized(sh).unwrap();
                check_jet(&c, &r, sh, &[-1.5, -0.2, 0.0, 0.9, 2.4], 1e-12);
            }
            assert_eq!(c.reparametrized(affine), None);
        }
        let big_wave = AngleWave2::new(arcs, 0.0, Sense::Forward, 0.0, 1.5e308, -1.5e308).unwrap();
        assert_eq!(
            Curve2::AngleWave(big_wave)
                .reparametrized(ParamShift::new(core::f64::consts::FRAC_PI_4)),
            None
        );

        // 5. BoostLine2: both axes & senses, non-zero rate; k != 1 -> None
        let boosts = Boosts::new(-1.0, 1.0, 3).unwrap();
        for axis in [AngleAxis::U, AngleAxis::V] {
            for sense in [Sense::Forward, Sense::Reversed] {
                let b = BoostLine2::new(boosts, axis, 0.2, sense, -0.5, 1.3).unwrap();
                let c = Curve2::BoostLine(b);
                let sh = ParamShift::new(-0.35);
                let r = c.reparametrized(sh).unwrap();
                check_jet(&c, &r, sh, &[-0.8, -0.1, 0.0, 0.4, 0.9], 1e-12);
                assert_eq!(c.reparametrized(affine), None);
            }
        }

        // 6. OnChart: affine shift + composed second shift + overflow -> None
        let cyl = Chart::new(
            Frame::WORLD,
            Sense::Forward,
            ChartKind::Cylinder {
                radius: Length::from_mm(2.0),
            },
        )
        .unwrap();
        let circ =
            Curve::from(Circle::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap());
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let oc = OnChart::new(
            circ,
            cyl,
            over,
            [
                cyl.inverse(Point3::new(2.0, 0.0, 0.0)),
                cyl.inverse(Point3::new(
                    2.0 * fmath::cos(1.0),
                    2.0 * fmath::sin(1.0),
                    0.0,
                )),
            ],
        )
        .unwrap();
        let c_oc = Curve2::OnChart(Arc::new(oc));
        let sh1 = ParamShift::try_affine(-0.4, 1.5).unwrap();
        let sh2 = ParamShift::try_affine(0.9, 0.5).unwrap();
        let r1 = c_oc.reparametrized(sh1).unwrap();
        check_jet(&c_oc, &r1, sh1, &[0.1, 0.5, 0.9], 1e-12);
        let r2 = r1.reparametrized(sh2).unwrap();
        let composed = sh1.then(sh2).unwrap();
        check_jet(&c_oc, &r2, composed, &[0.1, 0.5, 0.9], 1e-12);
        assert_eq!(
            r1.reparametrized(ParamShift::try_affine(1.5e308, 1.0).unwrap()),
            None
        );

        // 7. Nurbs: rational quadratic under affine shift, plus knot collapse -> None
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let n = NurbsCurve::new(
            kv,
            vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
            Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
        )
        .unwrap();
        let c_nurbs = Curve2::Nurbs(Arc::new(n));
        let sh_n = ParamShift::try_affine(2.0, 0.25).unwrap();
        let r_n = c_nurbs.reparametrized(sh_n).unwrap();
        assert_eq!(
            r_n.domain(),
            ParamDomain::Bounded(Extent1d::new(8.0, 12.0).unwrap())
        );
        check_jet(&c_nurbs, &r_n, sh_n, &[0.0, 0.25, 0.5, 0.75, 1.0], 1e-12);
        // Huge translation collapses distinct knots [0, 1] -> None
        assert_eq!(c_nurbs.reparametrized(ParamShift::new(1e17)), None);

        // 8. Unsupported analytic kinds (Circle, Ellipse, Parabola, Hyperbola) -> None
        for c in curves2(5) {
            if matches!(
                c,
                Curve2::Circle(_) | Curve2::Ellipse(_) | Curve2::Parabola(_) | Curve2::Hyperbola(_)
            ) {
                assert_eq!(c.reparametrized(ParamShift::NONE), None, "{c:?}");
                assert_eq!(c.reparametrized(affine), None, "{c:?}");
            }
        }
    }

    #[test]
    fn reversed_analytic_kinds_run_back_bit_for_bit() {
        let mut rng = Rng::new(31);
        let mut n = 0;
        for c in curves(5).iter().filter(|c| analytic(c)) {
            let r = c.reversed();
            assert_eq!(r.reversed(), *c);
            assert_eq!(r.domain(), c.domain());
            for t in params(&mut rng) {
                assert_eq!(bits3(r.point(-t)), bits3(c.point(t)), "{c:?} {t}");
                let (j, k): (CurveJet<4>, CurveJet<4>) =
                    (c.jet(t, Approach::Above), r.jet(-t, Approach::Below));
                assert_eq!(bits3(k.point), bits3(j.point));
                for (i, (d, e)) in j.d.iter().zip(&k.d).enumerate() {
                    let sign = if i % 2 == 0 { -1.0 } else { 1.0 };
                    let want = (*d * sign).to_array();
                    assert!(
                        want.iter().zip(e.to_array()).all(|(&w, g)| same(w, g)),
                        "{c:?} {t} d{}",
                        i + 1
                    );
                }
                n += 1;
            }
        }
        assert!(n > 4000, "{n}");
        for c in curves2(5).iter().filter(|c| !matches!(c, Curve2::Nurbs(_))) {
            let r = c.reversed();
            assert_eq!(r.reversed(), *c);
            for t in params(&mut rng) {
                assert_eq!(bits2(r.point(-t)), bits2(c.point(t)), "{c:?} {t}");
            }
        }
    }

    #[test]
    fn reversed_nurbs_runs_back_over_the_negated_domain() {
        let mut rng = Rng::new(32);
        let mut n = 0;
        for c in curves(6).iter().filter(|c| !analytic(c)) {
            let r = c.reversed();
            assert_eq!(r.reversed(), *c, "a second reversal gives the curve back");
            let (Some(d), Some(e)) = (bounded(c), bounded(&r)) else {
                panic!("a NURBS curve is bounded");
            };
            assert_eq!(e, d.negated());
            for _ in 0..16 {
                let t = d.min() + d.length() * rng.next_f64();
                for (side, other) in SIDES {
                    let (j, k): (CurveJet<2>, CurveJet<2>) = (c.jet(t, side), r.jet(-t, other));
                    let scale = max_abs(j.point.to_array()).max(1.0);
                    assert!(near3(k.point.to_vec(), j.point.to_vec(), scale, 1e-12));
                    let scale = max_abs(j.d[0].to_array()).max(scale);
                    assert!(near3(-k.d[0], j.d[0], scale, 1e-10), "{c:?} {t}");
                }
                n += 1;
            }
        }
        assert!(n > 400, "{n}");
        for c in curves2(6).iter().filter(|c| matches!(c, Curve2::Nurbs(_))) {
            assert_eq!(c.reversed().reversed(), *c);
        }
    }

    fn bounded(c: &Curve) -> Option<Extent1d> {
        match c.domain() {
            ParamDomain::Bounded(e) => Some(e),
            _ => None,
        }
    }

    #[test]
    fn restrict_splits_nurbs_and_keeps_the_rest() {
        let mut rng = Rng::new(33);
        for c in curves(7) {
            let Some(d) = bounded(&c) else {
                // Unbounded and periodic kinds carry no extent.
                let e = Extent1d::new(-2.0, 3.0).unwrap();
                assert_eq!(c.restrict(e).unwrap(), c);
                continue;
            };
            let Curve::Nurbs(n) = &c else { unreachable!() };
            let Curve::Nurbs(whole) = c.restrict(d).unwrap() else {
                unreachable!()
            };
            assert!(
                Arc::ptr_eq(n, &whole),
                "the domain itself is the same curve"
            );
            let at = |f: f64| d.min() + f * d.length();
            for (lo, hi) in [(0.25, 0.75), (0.0, 0.5), (0.5, 1.0), (0.1, 0.1 + 1e-9)] {
                let e = Extent1d::new(at(lo), at(hi)).unwrap();
                let r = c.restrict(e).unwrap();
                assert_eq!(bounded(&r), Some(e), "{c:?} {e:?}");
                for i in 0..=8 {
                    let t = e.min() + e.length() * f64::from(i) / 8.0;
                    let t = t.min(e.max());
                    let want = c.point(t);
                    let scale = max_abs(want.to_array()).max(1.0);
                    assert!(near3(r.point(t).to_vec(), want.to_vec(), scale, 1e-11));
                }
            }
            let past = Extent1d::new(at(0.5), at(1.0) + 1.0).unwrap();
            assert_eq!(
                c.restrict(past),
                Err(CurveError::OutsideDomain {
                    extent: past,
                    domain: d
                })
            );
            let point = Extent1d::point(at(rng.next_f64())).unwrap();
            assert_eq!(
                c.restrict(point),
                Err(CurveError::Degenerate(Degenerate::Extent {
                    at: point.min()
                }))
            );
        }
        for c in curves2(7) {
            if let Curve2::Nurbs(n) = &c {
                let d = n.domain();
                let e = Extent1d::new(d.min() + 0.25 * d.length(), d.max()).unwrap();
                assert_eq!(
                    c.restrict(e).unwrap().domain(),
                    Curve2::from(n.split(e.min()).unwrap().1).domain()
                );
            } else {
                assert_eq!(c.restrict(Extent1d::new(0.0, 1.0).unwrap()).unwrap(), c);
            }
        }
    }

    /// Random affine maps of every size, with translations, mirrors among them.
    fn maps(rng: &mut Rng) -> Vec<Affine> {
        let mut out = Vec::new();
        for scale in [1.0, 1e-3, 1e3] {
            for _ in 0..12 {
                let v = |rng: &mut Rng| {
                    Vec3::from(core::array::from_fn(|_| scale * rng.next_signed_unit()))
                };
                let (x, y, z, o) = (v(rng), v(rng), v(rng), v(rng));
                out.push(Affine::from_axes(x, y, z, o.to_point()));
            }
        }
        out
    }

    /// The bound on a mapped point: the map's largest column times the curve's reach.
    fn reach(a: &Affine, c: &Curve, t: f64) -> f64 {
        let col = [a.x_axis(), a.y_axis(), a.z_axis()]
            .map(Vec3::length)
            .into_iter()
            .fold(0.0, f64::max);
        let p = c.point(t);
        let size = match c {
            Curve::Line(l) => l.direction().length() * (1.0 + t.abs()),
            Curve::Circle(k) => k.radius().mm(),
            Curve::Ellipse(e) => e.semi_x().mm().max(e.semi_y().mm()),
            Curve::Parabola(k) => k.focal().mm() * (t * t + 2.0 * t.abs()),
            Curve::Hyperbola(k) => k.semi_x().mm().max(k.semi_y().mm()) * fmath::cosh(t),
            _ => 0.0,
        };
        max_abs(a.translation_part().to_array()) + 3.0 * col * (max_abs(p.to_array()) + size)
    }

    #[test]
    fn transformed_maps_every_point_and_tangent() {
        let mut rng = Rng::new(34);
        let maps = maps(&mut rng);
        let mut kinds = [0; 6];
        for c in curves(8) {
            for a in &maps {
                let (image, shift) = c.transformed(a).unwrap();
                kinds[match image {
                    Curve::Line(_) => 0,
                    Curve::Circle(_) => 1,
                    Curve::Ellipse(_) => 2,
                    Curve::Parabola(_) => 3,
                    Curve::Hyperbola(_) => 4,
                    _ => 5,
                }] += 1;
                if !matches!(
                    c,
                    Curve::Circle(_) | Curve::Ellipse(_) | Curve::Parabola(_) | Curve::Hyperbola(_)
                ) {
                    assert_eq!(shift, ParamShift::NONE);
                }
                let ts: Vec<f64> = match bounded(&c) {
                    Some(d) => (0..=8)
                        .map(|i| d.min() + d.length() * f64::from(i) / 8.0)
                        .collect(),
                    None => (0..16).map(|_| 10.0 * rng.next_signed_unit()).collect(),
                };
                for t in ts {
                    let (j, k): (CurveJet<1>, CurveJet<1>) = (
                        c.jet(t, Approach::Above),
                        image.jet(shift.apply(t), Approach::Above),
                    );
                    let scale = reach(a, &c, t);
                    let want = a.apply(j.point);
                    assert!(
                        near3(k.point.to_vec(), want.to_vec(), scale, 1e-13),
                        "{c:?} {a:?} {t}: {:?} {want:?}",
                        k.point
                    );
                    // The image's parameter runs `1 / stretch` as fast: the chain rule.
                    let dw = a.apply_vec(j.d[0]);
                    let dk = k.d[0] / shift.stretch();
                    let scale = scale.max(3.0 * max_abs(dw.to_array()));
                    assert!(near3(dk, dw, scale, 1e-12), "{c:?} {t} {dk:?} {dw:?}");
                }
            }
        }
        // Lines, circles under a random map (never a similarity) become ellipses, the open
        // conics stay themselves, and NURBS.
        assert_eq!(kinds[1], 0, "{kinds:?}");
        assert!(kinds.iter().filter(|&&k| k > 0).count() == 5, "{kinds:?}");
    }

    fn unit_circle(sense: Sense) -> Circle {
        Circle::new(Frame::WORLD, Length::from_mm(2.0), sense).unwrap()
    }

    fn linear(x: [f64; 3], y: [f64; 3], z: [f64; 3]) -> Affine {
        Affine::from_axes(Vec3::from(x), Vec3::from(y), Vec3::from(z), Point3::ORIGIN)
    }

    #[test]
    fn transformed_conics_against_closed_forms() {
        for sense in [Sense::Forward, Sense::Reversed] {
            let c = unit_circle(sense);
            // A rotation and a uniform scale keep a circle, with no shift.
            let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, -2.0, 0.5), 0.7)
                .unwrap();
            let scaled = Affine::uniform_scaling(Point3::new(-1.0, 0.0, 4.0), 2.5).unwrap() * turn;
            for (a, r) in [(turn, 2.0), (scaled, 5.0)] {
                let (Curve::Circle(k), shift) = c.transformed(&a).unwrap() else {
                    panic!("a similarity keeps a circle");
                };
                assert_eq!(shift, ParamShift::NONE);
                assert!((k.radius().mm() - r).abs() <= 8.0 * f64::EPSILON * r);
                assert_eq!(k.sense(), sense);
            }
            // A mirror keeps the images of x and y and the sense: z is their normal.
            let mirror = Affine::reflection(Point3::ORIGIN, Vec3::X).unwrap();
            let (Curve::Circle(k), shift) = c.transformed(&mirror).unwrap() else {
                panic!("a mirror keeps a circle");
            };
            assert_eq!(shift, ParamShift::NONE);
            assert_eq!(k.sense(), sense);
            assert_eq!(k.frame().x().as_vec(), -Vec3::X);
            assert_eq!(k.frame().z().as_vec(), -Vec3::Z);
            for t in [0.0, 0.5, 2.0, -1.25] {
                assert!(near3(
                    k.point(t).to_vec(),
                    mirror.apply(c.point(t)).to_vec(),
                    2.0,
                    4e-16
                ));
            }
            // A scale along the frame's axes: semi-axes 3r and 2r (or 2r and 3r), no shift.
            for (sx, sy) in [(3.0, 2.0), (2.0, 3.0)] {
                let a = linear([sx, 0.0, 0.0], [0.0, sy, 0.0], [0.0, 0.0, 1.0]);
                let (Curve::Ellipse(e), shift) = c.transformed(&a).unwrap() else {
                    panic!("a non-uniform scale makes an ellipse");
                };
                assert_eq!(shift, ParamShift::NONE);
                assert_eq!((e.semi_x().mm(), e.semi_y().mm()), (2.0 * sx, 2.0 * sy));
                assert_eq!(
                    (e.frame().x(), e.frame().z(), e.sense()),
                    (Frame::WORLD.x(), Frame::WORLD.z(), sense)
                );
            }
            // A shear: the semi-axes are r times the golden ratio and its inverse, their
            // product r^2 (the shear keeps area).
            let shear = linear([1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
            let (Curve::Ellipse(e), shift) = c.transformed(&shear).unwrap() else {
                panic!("a shear makes an ellipse");
            };
            let phi = 0.5 * (1.0 + 5.0_f64.sqrt());
            let (a, b) = (e.semi_x().mm(), e.semi_y().mm());
            let (big, small) = (a.max(b), a.min(b));
            assert!(
                (big - 2.0 * phi).abs() <= 1e-15 * 8.0 && (small - 2.0 / phi).abs() <= 1e-15 * 8.0
            );
            assert_eq!(e.frame().z(), Frame::WORLD.z());
            assert!(shift.by().abs() <= core::f64::consts::FRAC_PI_4);
            assert_eq!(e.sense(), sense);
            // A projection along the plane's normal keeps the circle (z's image is not used).
            let flat_z = linear([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 0.0]);
            assert!(matches!(c.transformed(&flat_z), Ok((Curve::Circle(_), _))));
            // A map that flattens the plane is refused.
            let flat_y = linear([1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
            assert_eq!(
                c.transformed(&flat_y).unwrap_err(),
                CurveError::Degenerate(Degenerate::SemiAxis {
                    axis: crate::SemiAxis::Y,
                    length: 0.0
                })
            );
            let nan = linear([f64::NAN, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
            assert_eq!(
                c.transformed(&nan).unwrap_err(),
                CurveError::NotFinite(Part::Map)
            );
        }
    }

    #[test]
    fn transformed_near_similarities_and_degenerate_images() {
        // Inside the similarity test (16 roundings) the image is the snapped one, within
        // twice the misfit; just past it the principal axes are ill-conditioned but the
        // image is not, and every point maps to a few roundings.
        let e = Ellipse::new(
            Frame::WORLD,
            Length::from_mm(1.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        let c = Curve::from(e);
        for (eps, tol) in [
            (1e-15, 2.0 * 16.0 * EPS),
            (1e-14, 2.0 * 16.0 * EPS),
            (1e-13, 4.0 * EPS),
            (1e-10, 4.0 * EPS),
        ] {
            let a = linear([1.0 + eps, 0.0, 0.0], [eps, 1.0, 0.0], [0.0, 0.0, 1.0]);
            let (image, shift) = c.transformed(&a).unwrap();
            for i in 0..32 {
                let t = f64::from(i) * 0.2;
                let want = a.apply(c.point(t));
                let got = image.point(shift.apply(t));
                assert!(
                    near3(got.to_vec(), want.to_vec(), 1.0, tol),
                    "{eps} {t} {:?}",
                    got - want
                );
            }
        }
        // A line taken to a point is refused.
        let l = Line::new(Point3::ORIGIN, Vec3::X).unwrap();
        let flat = linear([0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
        assert_eq!(
            Curve::from(l).transformed(&flat).unwrap_err(),
            CurveError::Degenerate(Degenerate::Direction { length: 0.0 })
        );
        // A NURBS curve's mapped points overflowing are the curve's own refusal.
        let big = linear([1e308, 0.0, 0.0], [0.0, 1e308, 0.0], [0.0, 0.0, 1e308]);
        for c in curves(9).iter().filter(|c| !analytic(c)).take(3) {
            let c = c
                .transformed(&Affine::uniform_scaling(Point3::ORIGIN, 1e3).unwrap())
                .unwrap()
                .0;
            assert!(matches!(c.transformed(&big), Err(CurveError::Nurbs(_))));
        }
    }
}
