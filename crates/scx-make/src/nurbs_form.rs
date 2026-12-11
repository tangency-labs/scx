// Written for solidcorex. Apache-2.0.
//! The exact NURBS form of a curve over an interval, shared by the constructors that build
//! NURBS surfaces from given curves (`ruled`, `coons`, `n_sided`), and the skin's form of a
//! circle's arc for the loft ([`skin_form`]).

use scx_curve::{Circle, Curve, CurveError, Ellipse};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_nurbs::conic::DEFAULT_ANGLE_TOL;
use scx_nurbs::{CircularArc, ConicDegree, KnotVector, NurbsCurve, NurbsError};

/// Why a curve has no exact NURBS form here.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum FormFault {
    /// The form's knots or points were refused.
    Nurbs(NurbsError),
    /// The interval is not inside a NURBS curve's domain, or is empty or not finite.
    Interval,
}

/// The exact NURBS form of `curve` over `interval`, on the curve's own parameter at the
/// ends ([`Curve::nurbs_over`], the form of [`Curve::nurbs_form`] over `interval`): a line's
/// degree-1 form, a circle's or an ellipse's rational quadratic arcs on the quarter grid of
/// its frame, a parabola's quadratic Bezier (the pin's `Parabola::make_nurb`), a hyperbola's
/// one rational quadratic arc, a NURBS curve restricted.
pub(crate) fn exact_form(curve: &Curve, interval: Extent1d) -> Result<NurbsCurve<3>, FormFault> {
    curve.nurbs_over(interval).map_err(|e| match e {
        CurveError::Nurbs(e) if !matches!(curve, Curve::Nurbs(_)) => FormFault::Nurbs(e),
        _ => FormFault::Interval,
    })
}

/// The pin's skin form of `curve` over `interval`: a circle's arc as the circle's own NURBS
/// twin (the pin's `Ellipse::make_nurb_owned_with_edge_tol`, `N_CreateCircArcTol` at the default
/// angle tolerance: [`NurbsCurve::circular_arc`], equal rational quadratic spans of at most a
/// quarter turn over the arc, uniform knots), with its domain `interval`; every other kind's
/// [`exact_form`]. The skin pairs its sections' curves by this parameter, so a lofted wall
/// between a line and an arc is the pin's surface only on this form: [`exact_form`]'s quarter
/// grid from the frame's x pairs the same points differently (SolidCraft #3111, #2570).
pub(crate) fn skin_form(curve: &Curve, interval: Extent1d) -> Result<NurbsCurve<3>, FormFault> {
    let Curve::Circle(c) = curve else {
        return exact_form(curve, interval);
    };
    let form = circle_form(c, interval)?;
    // the form's knots run over [0, 1]: its ends exactly the interval's
    let knots = on_interval(&form, interval);
    let knots = KnotVector::new(form.degree(), knots).map_err(FormFault::Nurbs)?;
    let weights = form.weights().map(<[f64]>::to_vec);
    NurbsCurve::new(knots, form.points().to_vec(), weights).map_err(FormFault::Nurbs)
}

/// The rational quadratic form of circle `c` over `interval` with its knots over `[0, 1]`
/// (its spans' joints at exact fractions there, whatever the interval).
///
/// # Errors
///
/// [`FormFault::Interval`] when the arc has no form.
pub(crate) fn circle_form(c: &Circle, interval: Extent1d) -> Result<NurbsCurve<3>, FormFault> {
    let frame = c.frame();
    let y = match c.sense() {
        Sense::Forward => frame.y().as_vec(),
        Sense::Reversed => -frame.y().as_vec(),
    };
    let arc = CircularArc {
        center: frame.origin().to_array(),
        x: frame.x().as_vec().to_array(),
        y: y.to_array(),
        radius: c.radius().mm(),
        start: interval.min().to_degrees(),
        end: interval.max().to_degrees(),
    };
    NurbsCurve::circular_arc(&arc, DEFAULT_ANGLE_TOL, ConicDegree::Quadratic)
        .map_err(|_| FormFault::Interval)
}

/// The rational quadratic form of ellipse `e` over `interval` with its knots over `[0, 1]`:
/// [`circle_form`]'s arc of the unit circle over the same angles (equal spans of at most a
/// quarter turn), its control points stretched onto the ellipse's axes (an affine map, exact on
/// a rational curve with its weights kept).
///
/// # Errors
///
/// [`FormFault::Interval`] when the arc has no form.
pub(crate) fn ellipse_form(e: &Ellipse, interval: Extent1d) -> Result<NurbsCurve<3>, FormFault> {
    let frame = e.frame();
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let y = match e.sense() {
        Sense::Forward => y,
        Sense::Reversed => -y,
    };
    let arc = CircularArc {
        center: [0.0; 3],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        radius: 1.0,
        start: interval.min().to_degrees(),
        end: interval.max().to_degrees(),
    };
    let unit = NurbsCurve::circular_arc(&arc, DEFAULT_ANGLE_TOL, ConicDegree::Quadratic)
        .map_err(|_| FormFault::Interval)?;
    let (a, b) = (e.semi_x().mm(), e.semi_y().mm());
    let o = frame.origin();
    let points = unit
        .points()
        .iter()
        .map(|q| (o + x * (a * q[0]) + y * (b * q[1])).to_array())
        .collect();
    let weights = unit.weights().map(<[f64]>::to_vec);
    let knots = on_interval(&unit, interval);
    let knots = KnotVector::new(unit.degree(), knots).map_err(FormFault::Nurbs)?;
    NurbsCurve::new(knots, points, weights).map_err(FormFault::Nurbs)
}

/// `form`'s knots (over `[0, 1]`) carried onto `interval`, its ends exactly the interval's.
fn on_interval(form: &NurbsCurve<3>, interval: Extent1d) -> Vec<f64> {
    let (t0, t1) = (interval.min(), interval.max());
    form.knots()
        .iter()
        .map(|&u| match u {
            _ if u <= 0.0 => t0,
            _ if u >= 1.0 => t1,
            _ => t0 + u * (t1 - t0),
        })
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_curve::Hyperbola;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::Approach;

    use super::*;

    /// A hyperbola's form over a span cut into arcs lies on the branch: every station of the
    /// form is within rounding of `(x / a)^2 - (y / b)^2 = 1` with `x > 0`, and its ends are
    /// the branch's at the interval's ends.
    #[test]
    fn a_hyperbola_s_form_lies_on_its_branch() {
        let frame = Frame::new(
            Point3::new(1.0, -2.0, 3.0),
            Vec3::new(0.3, 0.4, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let (a, b) = (2.0, 0.5);
        let h = Hyperbola::new(
            frame,
            Length::from_mm(a),
            Length::from_mm(b),
            Sense::Forward,
        )
        .unwrap();
        let curve = Curve::Hyperbola(h);
        for (t0, t1) in [(-0.4, 0.9), (-2.5, 3.0)] {
            let over = Extent1d::new(t0, t1).unwrap();
            let form = exact_form(&curve, over).unwrap();
            let at = |u: f64| {
                let [x, y, z] = form.point(u, Approach::Above).unwrap();
                Point3::new(x, y, z)
            };
            // the form's knots run on the curve's parameter at the ends
            let (k0, k1) = (t0, t1);
            for (k, t) in [(k0, t0), (k1, t1)] {
                let p = at(k);
                assert!(p.distance(curve.point(t)) <= 1e-12, "end {t}");
            }
            for i in 0..=64 {
                let u = k0 + (k1 - k0) * f64::from(i) / 64.0;
                let p = at(u) - frame.origin();
                let (x, y) = (p.dot(frame.x().as_vec()), p.dot(frame.y().as_vec()));
                assert!(
                    p.dot(frame.z().as_vec()).abs() <= 1e-12,
                    "off the plane at {u}"
                );
                let (xa, yb) = (x / a, y / b);
                let g = xa * xa - yb * yb - 1.0;
                assert!(x > 0.0 && g.abs() <= 1e-12, "{g} at {u} over [{t0}, {t1}]");
            }
        }
    }
}
