// Written for solidcorex. Apache-2.0.
//! The axes of an ellipse given by two conjugate semi-diameters.
//!
//! An affine map carries a circle `c + x cos s + y sin s` to `c + u cos s + v sin s`, where `u`
//! and `v` are the images of `x` and `y`: conjugate semi-diameters, in general neither square to
//! each other nor the longest and the shortest. `|u cos s + v sin s|^2` is
//! `(u.u + v.v) / 2 + cos 2s (u.u - v.v) / 2 + sin 2s (u.v)`, so it is greatest at
//! `s = atan2(2 u.v, u.u - v.v) / 2` and least a quarter turn on.

use crate::fmath;
use crate::vector2d::Vec2;
use crate::vector3d::Vec3;

/// An ellipse's semi-axes, square to each other up to rounding.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EllipseAxes<V> {
    /// The longer semi-axis.
    pub major: V,
    /// The shorter one, a quarter turn on the way from `u` to `v`.
    pub minor: V,
    /// The angle `s`, from `-pi/2` to `pi/2`, at which `u cos s + v sin s` is `major`.
    pub at: f64,
}

/// The least share of the longer axis that the shorter one must be over. A choice of conditioning:
/// not far below it the shorter axis is rounding alone.
const FLAT: f64 = 1e-12;

impl EllipseAxes<Vec3> {
    /// The axes of the ellipse `u cos s + v sin s` in space. A circle keeps `u` and `v`, up to
    /// rounding. Near a circle the axes' directions and the angle hang on the last digits of `u` and
    /// `v`; the ellipse they give is as accurate as any other.
    ///
    /// `None` for a diameter that is not finite, and for a flat ellipse: the shorter axis must be
    /// strictly longer than 1e-12 of the longer one. `None` too where an axis cannot be written in
    /// `f64`: a coordinate past the largest finite number, or a shorter axis that rounds to zero.
    #[must_use]
    pub fn of_conjugate(u: Vec3, v: Vec3) -> Option<Self> {
        let size = u.max_dimension().max(v.max_dimension());
        if !(u.is_finite() && v.is_finite() && size > 0.0) {
            return None;
        }
        // Lengths over the size, so that no square overflows or vanishes.
        let over = |w: Vec3| w.map(|c| c / size);
        let (p, q) = (over(u), over(v));
        // Adding zero takes the sign off a zero, which would turn the axes round.
        let at = 0.5 * fmath::atan2(2.0 * p.dot(q) + 0.0, p.dot(p) - q.dot(q) + 0.0);
        let (sin, cos) = fmath::sin_cos(at);
        let (major, minor) = (p * cos + q * sin, q * cos - p * sin);
        if minor.length() <= FLAT * major.length() {
            return None;
        }
        let (major, minor) = (major * size, minor * size);
        (major.is_finite() && minor.is_finite() && minor != Vec3::ZERO).then_some(Self {
            major,
            minor,
            at,
        })
    }
}

impl EllipseAxes<Vec2> {
    /// [`EllipseAxes::<Vec3>::of_conjugate`] in the plane.
    #[must_use]
    pub fn of_conjugate(u: Vec2, v: Vec2) -> Option<Self> {
        let flat = |w: Vec2| Vec3::new(w.x, w.y, 0.0);
        let axes = EllipseAxes::<Vec3>::of_conjugate(flat(u), flat(v))?;
        Some(Self {
            major: Vec2::from_xy(axes.major),
            minor: Vec2::from_xy(axes.minor),
            at: axes.at,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const PI: f64 = core::f64::consts::PI;

    /// An ellipse 5 by 2 in a slanted plane, given by any pair of conjugate semi-diameters, gives
    /// back its axes, at every size.
    #[test]
    fn any_conjugate_pair_gives_the_axes() {
        let (x, y) = (Vec3::new(0.6, 0.0, 0.8), Vec3::new(0.0, 1.0, 0.0));
        for size in [1e-200, 1e-3, 1.0, 1e6, 1e200] {
            let (a, b) = (x * (5.0 * size), y * (2.0 * size));
            for i in -20..=20 {
                let (s, c) = fmath::sin_cos(f64::from(i) * 0.17);
                let (u, v) = (a * c + b * s, b * c - a * s);
                let got = EllipseAxes::<Vec3>::of_conjugate(u, v).unwrap();
                let same = |p: Vec3, q: Vec3| {
                    (p - q).max_dimension().min((p + q).max_dimension()) < 1e-14 * 5.0 * size
                };
                assert!(
                    same(got.major, a) && same(got.minor, b),
                    "{size} {i} {got:?}"
                );
                assert!(got.at > -0.5 * PI - 1e-15 && got.at <= 0.5 * PI);
            }
        }
    }

    /// The image of the unit circle under the shear `(x + y, y)`: the semi-axes are the golden
    /// ratio and its inverse, their product the map's determinant 1.
    #[test]
    fn a_sheared_circle_has_golden_axes() {
        let got =
            EllipseAxes::<Vec2>::of_conjugate(Vec2::new(1.0, 0.0), Vec2::new(1.0, 1.0)).unwrap();
        let golden = 0.5 * (1.0 + 5.0_f64.sqrt());
        assert!((got.major.length() - golden).abs() < 1e-15);
        assert!((got.minor.length() - 1.0 / golden).abs() < 1e-15);
        assert!(got.major.dot(got.minor).abs() < 1e-15);
    }

    /// A circle keeps the two it was given, whatever the sign of a zero; with the longer one
    /// second, the axes are they, a quarter turn on.
    #[test]
    fn square_diameters_stay() {
        for zero in [0.0, -0.0] {
            let (x, y) = (Vec2::new(3.0, zero), Vec2::new(zero, 3.0));
            let circle = EllipseAxes::<Vec2>::of_conjugate(x, y).unwrap();
            assert_eq!((circle.major, circle.minor, circle.at), (x, y, 0.0));
            let long = EllipseAxes::<Vec2>::of_conjugate(x, y * 2.0).unwrap();
            assert!((long.major - y * 2.0).length() < 1e-15, "{long:?}");
            assert!((long.minor + x).length() < 1e-15, "{long:?}");
        }
    }

    /// Diameters that are finite can have a longer axis that is not, or a shorter one that is
    /// nothing: no axes. Half the size, or a shorter axis that is still a number, has them.
    #[test]
    fn axes_that_are_no_numbers_are_none() {
        let sheared = |m: f64| {
            EllipseAxes::<Vec3>::of_conjugate(Vec3::new(m, 0.0, 0.0), Vec3::new(m, m, 0.0))
        };
        assert_eq!(sheared(f64::MAX), None);
        let half = sheared(0.5 * f64::MAX).unwrap();
        let golden = 0.5 * (1.0 + 5.0_f64.sqrt());
        let size = half.major.length_and_unit().unwrap().0 / (0.5 * f64::MAX);
        assert!((size - golden).abs() < 1e-14, "{size}");

        let thin = |x: f64, y: f64| {
            EllipseAxes::<Vec2>::of_conjugate(Vec2::new(x, 0.0), Vec2::new(0.0, y))
        };
        let least = f64::from_bits(1);
        let small = thin(least * 1024.0, least).unwrap();
        assert_eq!(small.minor, Vec2::new(0.0, least));
        // Square to each other at a slant, the shorter one under half the least number a side.
        let u = Vec2::new(least * 1024.0, least * 1024.0);
        assert_eq!(
            EllipseAxes::<Vec2>::of_conjugate(u, u + Vec2::new(least, 0.0)),
            None
        );
    }

    /// The shorter axis must be over 1e-12 of the longer: exactly that share is flat.
    #[test]
    fn the_least_share_itself_is_flat() {
        let thin =
            |y: f64| EllipseAxes::<Vec2>::of_conjugate(Vec2::new(1.0, 0.0), Vec2::new(0.0, y));
        assert_eq!(thin(1e-12), None);
        assert!(thin(1.000_001e-12).is_some());
    }

    #[test]
    fn a_flat_one_has_no_axes() {
        let x = Vec2::new(1.0, 2.0);
        for (u, v) in [
            (x, x * -3.0),
            (x, Vec2::new(0.0, 0.0)),
            (Vec2::new(0.0, 0.0), Vec2::new(0.0, 0.0)),
            (x, Vec2::new(f64::NAN, 0.0)),
            (Vec2::new(f64::INFINITY, 0.0), x),
        ] {
            assert_eq!(EllipseAxes::<Vec2>::of_conjugate(u, v), None);
        }
    }
}
