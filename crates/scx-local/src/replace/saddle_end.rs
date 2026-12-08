// Written for solidcorex. Apache-2.0.
//! An edge's section ended on a known vertex it passes near, where the vertex is a junction
//! of branches of two surfaces fitted within an allowance (row `PF2256`, the pin's
//! `end_on_previous_tangent`, #27200, in `surface_intersector/p4.rs`).
//!
//! Where two surfaces are tangent at a point and their separation `g` has a saddle there,
//! the true section is an X through the point. Moved by up to `eps` off their true places
//! (a fitted offset net's allowance), the surfaces' section is a hyperbola that passes the
//! point at a distance up to a reach set by `eps` and the saddle's curvature. The pin's trace
//! runs onto the junction and ends its last span on the foot there; scx's field path traces
//! the hyperbola faithfully, and the edge's curve misses its vertex by that distance
//! (shell/26766: 8.7e-3 from the vertex).
//!
//! The reach: in the tangent plane of the first surface at the vertex, with `n` its normal,
//! `g(x) = n . (S_B(x) - S_A(x))` is `sin(theta) |x|` (the normals' angle) at most in its
//! linear part and `x^T H x / 2` in its quadratic part, `H = II_A - II_B` (the second forms
//! about `n`). With `H` indefinite, eigenvalues `lp > 0 > lm`, `lambda = min(lp, -lm)`,
//! and the true surfaces within `eps` of the given ones, the given `g` at radius `r` is
//! positive along `H`'s positive eigenvector and negative along its negative one as soon as
//! `lambda r^2 / 2 > eps + sin(theta) r`, so the given section passes within
//! `r = (sin(theta) + sqrt(sin(theta)^2 + 2 lambda eps)) / lambda` of the vertex.
//!
//! The second-order model is read from the surfaces' exact second derivatives at the
//! vertex's feet; the third-order remainder of `g` over the disc of that radius is not
//! bounded yet ([`Owed::SaddleReach`]): the vertex missed is recorded Sampled, its accuracy the
//! measured miss. Retire after AR-1, which proves on the exact offsets where they meet.

use scx_brep::FaceId;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::Work;
use crate::error::LocalError;

/// Within how far of `at` the section of the new surfaces of `faces` must pass when `at` is
/// a saddle junction of them that their allowances may have parted ([`self`] module docs):
/// `None` where `at` is not within each face's allowance of its surface, the surfaces are not
/// tangent enough there for a saddle to hold the section, or their separation has no saddle.
///
/// A face's allowance is its new surface's certified fit accuracy where it is a fitted net
/// (`Work::fits`, the offset's bound of the net from the exact offset), else the point
/// tolerance; never less than the point tolerance.
pub(super) fn reach(
    w: &mut Work<'_, '_>,
    faces: [FaceId; 2],
    at: Point3,
) -> Result<Option<f64>, LocalError> {
    let mut feet = Vec::with_capacity(2);
    let mut eps = 0.0;
    for f in faces {
        let s = w.surface_of(f)?.clone();
        let allowance = w.fits.get(&f).map_or(w.tol, |a| a.length().mm().max(w.tol));
        let (uv, d) = w.foot(&s, at)?;
        if d > allowance {
            return Ok(None);
        }
        eps += allowance;
        feet.push((s, uv));
    }
    let [(sa, ua), (sb, ub)] = &feet[..] else {
        return Ok(None);
    };
    Ok(saddle_reach((sa, *ua), (sb, *ub), eps))
}

/// The reach of the section of `sa` and `sb` about the point at `ua` on `sa` and `ub` on `sb`
/// when each may be off its true place by a total of `eps` ([`self`] module docs): `None`
/// where a normal or a curvature is not read there or the separation has no saddle.
fn saddle_reach(
    (sa, ua): (&Surface, Point2),
    (sb, ub): (&Surface, Point2),
    eps: f64,
) -> Option<f64> {
    let side = [Approach::Above; 2];
    let (na, nb) = (sa.normal(ua, side)?, sb.normal(ub, side)?);
    let (na, nb) = (na.as_vec(), nb.as_vec());
    let sign = if na.dot(nb) < 0.0 { -1.0 } else { 1.0 };
    let sin = na.cross(nb).length();
    let [_, e1, e2] = na.make_unit_ortho_vectors(None).ok()?;
    let (e1, e2) = (e1.as_vec(), e2.as_vec());
    let diag = (e1 + e2) * core::f64::consts::FRAC_1_SQRT_2;
    // The second forms' difference along a tangent direction, about `na`.
    let bend = |d| -> Option<f64> {
        let a = sa.normal_curvature(ua, side, d)?.along;
        let b = sb.normal_curvature(ub, side, d)?.along * sign;
        Some(a - b)
    };
    let (a, c, m) = (bend(e1)?, bend(e2)?, bend(diag)?);
    let b = m - 0.5 * (a + c);
    let (mean, gap) = (0.5 * (a + c), (0.25 * (a - c) * (a - c) + b * b).sqrt());
    let (lp, lm) = (mean + gap, mean - gap);
    if !(lp > 0.0 && lm < 0.0) {
        return None;
    }
    let lambda = lp.min(-lm);
    let r = (sin + (sin * sin + 2.0 * lambda * eps).sqrt()) / lambda;
    r.is_finite().then_some(r)
}

/// The record of the vertex an edge ended on by [`reach`] misses, with the measured miss.
pub(super) fn record(miss: Accuracy) -> scx_num::cert::Recorded {
    scx_num::cert::Recorded {
        acc: miss,
        basis: scx_num::cert::Basis::Sampled {
            owed: scx_num::cert::Owed::SaddleReach,
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_surface::Cylinder;

    /// Two cylinders crossed at right angles and tangent at the origin, both on the same side
    /// of their shared tangent plane: radius 1 about the y axis and radius 2 about the x axis,
    /// their separation `x^2 / 2 - y^2 / 4` to second order, a saddle with eigenvalues `1` and
    /// `-1/2`. Moved apart by up to `eps`, their section passes within `sqrt(2 eps / (1/2))`
    /// of the origin (`2 sqrt(eps)`).
    #[test]
    fn crossed_tangent_cylinders_part_by_the_saddle_reach() {
        let a = Surface::Cylinder(
            Cylinder::new(
                Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Y, Vec3::X).unwrap(),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let b = Surface::Cylinder(
            Cylinder::new(
                Frame::new(Point3::new(0.0, 0.0, 2.0), Vec3::X, Vec3::Y).unwrap(),
                Length::from_mm(2.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let o = Point3::new(0.0, 0.0, 0.0);
        let foot = |s: &Surface| {
            let mut budget = scx_num::budget::Budget::unlimited();
            s.invert(o, None, None, &mut budget, &scx_num::budget::Stop::new())
                .unwrap()
                .foot()
                .at
        };
        let (ua, ub) = (foot(&a), foot(&b));
        for eps in [1e-5, 1e-3] {
            let r = saddle_reach((&a, ua), (&b, ub), eps).unwrap();
            assert!((r - 2.0 * eps.sqrt()).abs() <= 1e-9 * r, "eps {eps}: {r}");
        }
    }

    /// Two parallel cylinders tangent along a line have no saddle: their separation is
    /// semi-definite, and no reach is given.
    #[test]
    fn parallel_tangent_cylinders_have_no_saddle_reach() {
        let a = Surface::Cylinder(
            Cylinder::new(
                Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Y, Vec3::X).unwrap(),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let b = Surface::Cylinder(
            Cylinder::new(
                Frame::new(Point3::new(0.0, 0.0, 2.0), Vec3::Y, Vec3::X).unwrap(),
                Length::from_mm(2.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let o = Point3::new(0.0, 0.0, 0.0);
        let foot = |s: &Surface| {
            let mut budget = scx_num::budget::Budget::unlimited();
            s.invert(o, None, None, &mut budget, &scx_num::budget::Stop::new())
                .unwrap()
                .foot()
                .at
        };
        assert_eq!(saddle_reach((&a, foot(&a)), (&b, foot(&b)), 1e-5), None);
    }
}
