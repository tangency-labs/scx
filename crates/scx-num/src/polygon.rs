// Written for solidcorex. Apache-2.0.
//! Measures of polygons given as point slices: the signed area of a plane ring (shoelace),
//! even-odd containment, and the vector area of a ring in space (Newell).
//!
//! Not upstream: SolidCraft's `Ring::signed_area`, `Ring::contains` and `Ring::area_vector`
//! (research 95 B16). A ring is closed implicitly: its last point joins its first.

use crate::vector2d::Point2;
use crate::vector3d::{Point3, Vec3};

/// The signed area of the closed ring `ring`: `½ Σ (p_i × p_{i+1})`, summed in the ring's
/// order, positive when it runs counter-clockwise. 0 for fewer than three points.
#[must_use]
pub fn signed_area<P: Copy + Into<Point2>>(ring: &[P]) -> f64 {
    if ring.len() < 3 {
        return 0.0;
    }
    0.5 * ring
        .iter()
        .zip(ring.iter().cycle().skip(1))
        .map(|(&p, &q)| {
            let (p, q) = (p.into(), q.into());
            p.x * q.y - q.x * p.y
        })
        .sum::<f64>()
}

/// Even-odd containment: whether a ray from `p` along +x crosses the closed ring `ring` an
/// odd number of times. An edge counts where its ends lie on either side of `p`'s height
/// (one above, one at or below) and it crosses the ray right of `p`. A point on the ring may
/// fall either way.
#[must_use]
pub fn contains<P: Copy + Into<Point2>>(ring: &[P], p: Point2) -> bool {
    let mut inside = false;
    for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
        let (a, b): (Point2, Point2) = (a.into(), b.into());
        if (a.y > p.y) != (b.y > p.y) && p.x < a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x) {
            inside = !inside;
        }
    }
    inside
}

/// The vector area of the closed ring `ring` in space (Newell's method): `½ Σ p_i × p_{i+1}`.
/// Its direction is the normal the ring turns about and its length the area it encloses when
/// flat; its dot with a unit vector is the area seen along it, positive where the ring runs
/// counter-clockwise about that vector.
#[must_use]
pub fn vector_area(ring: &[Point3]) -> Vec3 {
    ring.iter()
        .zip(ring.iter().cycle().skip(1))
        .fold(Vec3::ZERO, |s, (a, b)| s + a.to_vec().cross(b.to_vec()))
        * 0.5
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Fewer than three points have the area `+0`, however far out they are.
    #[test]
    fn fewer_than_three_points_have_no_area() {
        let far = [[1e200, 1e200], [-1e200, 1e200], [0.0, 0.0]];
        for n in 0..3 {
            assert_eq!(signed_area(&far[..n]).to_bits(), 0, "{n}");
        }
    }

    #[test]
    fn square_area_containment_and_vector_area() {
        let sq = [
            Point2::new(0.0, 0.0),
            Point2::new(2.0, 0.0),
            Point2::new(2.0, 2.0),
            Point2::new(0.0, 2.0),
        ];
        assert_eq!(signed_area(&sq), 4.0);
        let rev: Vec<Point2> = sq.iter().rev().copied().collect();
        assert_eq!(signed_area(&rev), -4.0);
        assert_eq!(signed_area(&[[0.0, 0.0], [2.0, 0.0], [2.0, 3.0]]), 3.0);
        assert_eq!(signed_area::<Point2>(&[]), 0.0);
        assert_eq!(signed_area(&sq[..2]), 0.0);
        assert!(contains(&sq, Point2::new(1.0, 1.0)));
        assert!(contains(&rev, Point2::new(1.0, 1.0)));
        assert!(!contains(&sq, Point2::new(3.0, 1.0)));
        assert!(!contains(&sq, Point2::new(1.0, -0.5)));
        assert!(!contains::<Point2>(&[], Point2::ORIGIN));
        // A ring with a notch: the notch is outside.
        let notch = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [2.0, 1.0], [0.0, 4.0]];
        assert!(!contains(&notch, Point2::new(2.0, 3.0)));
        assert!(contains(&notch, Point2::new(2.0, 0.5)));
        let tilted = [
            Point3::new(0.0, 0.0, 1.0),
            Point3::new(2.0, 0.0, 1.0),
            Point3::new(2.0, 2.0, 1.0),
            Point3::new(0.0, 2.0, 1.0),
        ];
        assert_eq!(vector_area(&tilted), Vec3::new(0.0, 0.0, 4.0));
        let up = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 3.0, 0.0),
            Point3::new(0.0, 3.0, 2.0),
        ];
        assert_eq!(vector_area(&up), Vec3::new(3.0, 0.0, 0.0));
        assert_eq!(vector_area(&[]), Vec3::ZERO);
    }
}
