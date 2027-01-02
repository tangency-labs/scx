// Written for solidcorex. Apache-2.0.
//! A planar NURBS net's plane chart (the pin's `eval::planar_tensor`): the plane its whole
//! control hull lies in, a curve's exact parameter curve in that plane, the box of such
//! parameter curves, and whether a trim runs along the four sides of a parameter rectangle.
//!
//! | pin | here |
//! |---|---|
//! | `PlanarTensor`, `PlanarTensor::of` | [`PlanarTensor`], [`PlanarTensor::of`] |
//! | `PlanarTensor::parameter_curve` | [`PlanarTensor::parameter_curve`] |
//! | `PlanarTensor::parameter_box` | [`PlanarTensor::parameter_box`] |
//! | `rectangular_trim` | [`rectangular_trim`] |
//!
//! The pin's `of` takes any evaluated surface and answers only for a NURBS one; here it takes
//! the NURBS net. Its parameter curves are the pin's `Spline` and `RationalSpline` kinds, one
//! [`NurbsCurve`] here: a polynomial curve's controls are projected, a rational one's
//! homogeneous controls (`w (P - O)` on each axis, the weights kept), so the parameter curve
//! runs in the curve's own parameter.

use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use crate::NurbsSurface;
use crate::parameter_line::{homogeneous_net, homogeneous_points};

/// How thin a control hull is to count as planar, relative to its size (the pin's
/// `64 eps` in `PlanarTensor::of`).
pub const PLANAR_HULL: f64 = 64.0 * f64::EPSILON;

/// The frame of a planar net with positive weights (the pin's `PlanarTensor`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlanarTensor {
    /// The surface's point at the middle of the domain: on the plane.
    pub origin: Point3,
    /// The first unit direction: `S_u` there.
    pub u: UnitVec3,
    /// The second: `n x u`, `n` the normal there.
    pub v: UnitVec3,
}

/// A homogeneous control's point, where its weight is positive and the point finite.
fn project([x, y, z, w]: [f64; 4]) -> Option<Point3> {
    if !w.is_finite() || w <= 0.0 {
        return None;
    }
    let p = Point3::new(x / w, y / w, z / w);
    [p.x, p.y, p.z].into_iter().all(f64::is_finite).then_some(p)
}

impl PlanarTensor {
    /// The plane of `surface`, read at the middle of `domain` (`[[u0, u1], [v0, v1]]`), where
    /// every control point lies within [`PLANAR_HULL`] of the hull's size from it (the
    /// middle point included); `None` otherwise, for a weight not positive, or where the
    /// partials there give no frame.
    #[must_use]
    pub fn of(surface: &NurbsSurface<3>, domain: [[f64; 2]; 2]) -> Option<Self> {
        let mid = domain.map(|[a, b]| (a + b) * 0.5);
        let jet = surface.jet::<1>(mid, [Approach::Above; 2]).ok()?;
        let origin = Point3::from_array(jet.get(0, 0)?);
        let u = Vec3::from_array(jet.get(1, 0)?).normalized()?;
        let dv = Vec3::from_array(jet.get(0, 1)?).normalized()?;
        let normal = u.as_vec().cross(dv.as_vec()).normalized()?.as_vec();
        let controls = homogeneous_net(surface);
        let anchor = project(*controls.first()?)?;
        let mut scale: f64 = 0.0;
        let mut distance = (origin - anchor).dot(normal).abs();
        for &control in &controls {
            let offset = project(control)? - anchor;
            scale = scale.max(offset.length());
            distance = distance.max(offset.dot(normal).abs());
        }
        if !scale.is_finite() || distance > PLANAR_HULL * scale {
            return None;
        }
        let v = normal.cross(u.as_vec()).normalized()?;
        Some(Self { origin, u, v })
    }

    /// `curve`'s controls projected into the plane, on its knots and weights: the exact
    /// parameter curve of a curve in the plane, in the curve's own parameter. `None` where
    /// the projected controls do not make a curve (not finite).
    #[must_use]
    pub fn parameter_curve(&self, curve: &NurbsCurve<3>) -> Option<NurbsCurve<2>> {
        let (o, u, v) = (self.origin.to_vec(), self.u.as_vec(), self.v.as_vec());
        let point = |[x, y, z, w]: [f64; 4]| {
            let d = Vec3::new(x, y, z) - o * w;
            [d.dot(u), d.dot(v)]
        };
        let knots = curve.knot_vector().clone();
        match curve.weights() {
            None => {
                let points = homogeneous_points(curve).into_iter().map(point).collect();
                NurbsCurve::new(knots, points, None).ok()
            }
            Some(weights) => {
                let weighted = homogeneous_points(curve).into_iter().map(point).collect();
                NurbsCurve::from_homogeneous(knots, weighted, weights.to_vec()).ok()
            }
        }
    }

    /// The box `[[u0, u1], [v0, v1]]` of the control points of `curves`, where it has room on
    /// both axes; `None` otherwise. (A [`NurbsCurve`]'s points are finite and its weights
    /// positive, the pin's other refusals here.)
    #[must_use]
    pub fn parameter_box<'a>(
        curves: impl IntoIterator<Item = &'a NurbsCurve<2>>,
    ) -> Option<[[f64; 2]; 2]> {
        let points = curves.into_iter().flat_map(NurbsCurve::points);
        let b = Extent2d::hull(points.map(|&p| Point2::from(p)))?;
        let bounds = [[b.x_min(), b.x_max()], [b.y_min(), b.y_max()]];
        bounds.iter().all(|[a, b]| a < b).then_some(bounds)
    }
}

/// Which side of the rectangle `span` each control of a curve lies on (the pin's sides 0 to
/// 3: `u0`, `u1`, `v0`, `v1`), within a millionth of the span (at least `1e-9`) across it.
fn on_side(point: [f64; 2], side: usize, span: [[f64; 2]; 2]) -> bool {
    let [[u0, u1], [v0, v1]] = span;
    let [eu, ev] = span.map(|[a, b]| ((b - a) * 1e-6).max(1e-9));
    let [u, v] = point;
    match side {
        0 => (u - u0).abs() <= eu && v >= v0 - ev && v <= v1 + ev,
        1 => (u - u1).abs() <= eu && v >= v0 - ev && v <= v1 + ev,
        2 => (v - v0).abs() <= ev && u >= u0 - eu && u <= u1 + eu,
        3 => (v - v1).abs() <= ev && u >= u0 - eu && u <= u1 + eu,
        _ => false,
    }
}

/// Whether every curve of a trim runs along one side of the rectangle `span`, every control
/// on it, and all four sides are run along (the pin's `rectangular_trim`).
#[must_use]
pub fn rectangular_trim(curves: &[NurbsCurve<2>], span: [[f64; 2]; 2]) -> bool {
    let mut used = [false; 4];
    for curve in curves {
        let side = (0..4).find(|&side| {
            !curve.points().is_empty() && curve.points().iter().all(|&p| on_side(p, side, span))
        });
        let Some(slot) = side.and_then(|s| used.get_mut(s)) else {
            return false;
        };
        *slot = true;
    }
    used.into_iter().all(|side| side)
}
