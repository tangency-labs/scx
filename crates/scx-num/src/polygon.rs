// Written for solidcorex. Apache-2.0.
//! Measures of polygons given as point slices: the signed area of a plane ring (shoelace),
//! even-odd containment, and the vector area of a ring in space (Newell); and the convex hull
//! of points seen in a plane.
//!
//! Not upstream: SolidCraft's `Ring::signed_area`, `Ring::contains` and `Ring::area_vector`
//! (research 95 B16). A ring is closed implicitly: its last point joins its first.

use std::cmp::Ordering;

use crate::predicates::orient2d;
use crate::vector2d::Point2;
use crate::vector3d::{Point3, Vec3};

/// The signed area of the closed ring `ring`, positive when it runs counter-clockwise (the
/// shoelace sum). 0 for fewer than three points.
///
/// The points are taken from the first one, `½ Σ (p_i - p_0) × (p_{i+1} - p_0)` in the ring's
/// order: the products stay at the ring's own size, so a small ring far from the origin keeps
/// its area and its sign.
#[must_use]
pub fn signed_area<P: Copy + Into<Point2>>(ring: &[P]) -> f64 {
    let Some((&first, rest)) = ring.split_first() else {
        return 0.0;
    };
    let first: Point2 = first.into();
    let from_first = |p: P| p.into() - first;
    0.5 * rest
        .iter()
        .zip(rest.iter().skip(1))
        .fold(0.0, |sum, (&p, &q)| {
            sum + from_first(p).cross(from_first(q))
        })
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

/// The vector area of the closed ring `ring` in space (Newell's method), zero for fewer than
/// three points. Its direction is the normal the ring turns about and its length the area it
/// encloses when flat; its dot with a unit vector is the area seen along it, positive where the
/// ring runs counter-clockwise about that vector.
///
/// The points are taken from the first one, as in [`signed_area`].
#[must_use]
pub fn vector_area(ring: &[Point3]) -> Vec3 {
    let Some((&first, rest)) = ring.split_first() else {
        return Vec3::ZERO;
    };
    rest.iter()
        .zip(rest.iter().skip(1))
        .fold(Vec3::ZERO, |s, (&a, &b)| s + (a - first).cross(b - first))
        * 0.5
}

/// The corners of the convex hull of `points`, each where `at` puts it in the plane:
/// counter-clockwise from the least x (the least y among those), no three on a line. The two
/// ends where all lie on one line, one point where they are one, none for none. Exact, by
/// [`orient2d`], for finite places.
///
/// `-0` and `+0` are one coordinate. Each corner is given back as it came; of points at one
/// place, the first.
///
/// Andrew's monotone chain, `O(n log n)`.
#[must_use]
pub fn convex_hull<P: Copy>(
    points: impl IntoIterator<Item = P>,
    at: impl Fn(P) -> Point2,
) -> Vec<P> {
    let mut seen: Vec<(Point2, P)> = points.into_iter().map(|p| (at(p), p)).collect();
    seen.sort_by(|(a, _), (b, _)| {
        // `+ 0.0`: `total_cmp` puts -0 before +0, and the chains need the order of the numbers
        let [ax, ay, bx, by] = [a.x, a.y, b.x, b.y].map(|c| c + 0.0);
        ax.total_cmp(&bx).then(ay.total_cmp(&by))
    });
    seen.dedup_by(|a, b| a.0 == b.0);
    if seen.len() < 3 {
        return seen.into_iter().map(|(_, p)| p).collect();
    }
    // the corners from the first point to the last, the hull on the left
    let chain = |way: &mut dyn Iterator<Item = &(Point2, P)>| {
        let mut kept: Vec<(Point2, P)> = Vec::new();
        for &x in way {
            while let [.., (a, _), (b, _)] = kept.as_slice()
                && orient2d(*a, *b, x.0) != Ordering::Greater
            {
                kept.pop();
            }
            kept.push(x);
        }
        // the other chain starts there
        kept.pop();
        kept
    };
    let there = chain(&mut seen.iter());
    let back = chain(&mut seen.iter().rev());
    there.into_iter().chain(back).map(|(_, p)| p).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fmath;

    /// The corners of `points`' hull.
    fn hull(points: &[[f64; 2]]) -> Vec<[f64; 2]> {
        convex_hull(points.iter().copied(), Point2::from)
    }

    /// The corners alone are kept, whatever order the points come in: not a point inside, on a
    /// side, or given twice.
    #[test]
    fn a_hull_is_its_corners() {
        let square = [[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]];
        let mut all = vec![[1.0, 1.0], [1.0, 0.0], [2.0, 2.0], [0.0, 1.0]];
        all.extend(square);
        for _ in 0..all.len() {
            all.rotate_left(1);
            assert_eq!(hull(&all), square);
        }
        // a segment, a point and nothing
        let ends = [[0.0, 0.0], [2.0, 2.0]];
        assert_eq!(hull(&[ends[1], [1.0, 1.0], ends[0], ends[1]]), ends);
        assert_eq!(hull(&[ends[1]; 4]), [ends[1]]);
        assert!(hull(&[]).is_empty());
    }

    /// `-0` and `+0` are one coordinate, along x and along y: with every choice of their signs
    /// the hull has the same corners (#2962).
    #[test]
    fn a_hull_does_not_see_the_sign_of_a_zero() {
        let line = [[0.0, -2.0], [0.0, 2.0], [0.0, -1.0]];
        // corners on both axes, and points between them
        let kite = [
            [-2.0, 0.0],
            [0.0, -2.0],
            [2.0, 0.0],
            [0.0, 2.0],
            [0.0, -1.0],
            [-1.0, 0.0],
            [0.0, 0.0],
        ];
        for (points, corners) in [(&line[..], &line[..2]), (&kite[..], &kite[..4])] {
            for signs in 0..1_u32 << (2 * points.len()) {
                let sign = |k: usize, c: f64| {
                    if c == 0.0 && signs >> k & 1 == 1 {
                        -0.0
                    } else {
                        c
                    }
                };
                let signed: Vec<[f64; 2]> = (0_usize..)
                    .zip(points)
                    .map(|(i, &[x, y])| [sign(2 * i, x), sign(2 * i + 1, y)])
                    .collect();
                assert_eq!(hull(&signed), corners, "{signed:?}");
            }
        }
    }

    /// The turns are exact: a corner a rounding step off a side is kept, and on the side it is
    /// not.
    #[test]
    fn a_hull_keeps_a_corner_a_rounding_step_off_a_side() {
        let (a, b) = ([0.1, 0.1], [0.3, 0.3]);
        let on = [0.2, 0.2];
        let off = [0.2, 0.2_f64.next_down()];
        assert_eq!(hull(&[a, b, on]), [a, b]);
        assert_eq!(hull(&[a, b, off]), [a, off, b]);
    }

    /// Points in space, seen from above: each corner comes back whole, the first of those at
    /// one place.
    #[test]
    fn a_hull_gives_the_points_back() {
        let p = |x, y, z| Point3::new(x, y, z);
        let given = [
            p(0.0, 0.0, 5.0),
            p(1.0, 0.0, 6.0),
            p(0.0, 1.0, 7.0),
            p(1.0, 0.0, 8.0),
            p(0.25, 0.25, 9.0),
        ];
        let seen = convex_hull(given, |q| Point2::new(q.x, q.y));
        assert_eq!(seen, given[..3]);
    }

    /// Fewer than three points have the area `+0`, however far out they are.
    #[test]
    fn fewer_than_three_points_have_no_area() {
        let far = [[1e200, 1e200], [-1e200, 1e200], [0.0, 0.0]];
        for n in 0..3 {
            assert_eq!(signed_area(&far[..n]).to_bits(), 0, "{n}");
        }
    }

    /// A small ring keeps its area and its turn at map coordinates, where one product of two
    /// coordinates rounds by more than the whole area.
    #[test]
    fn a_small_ring_far_out_keeps_its_area() {
        let square = [[95.0, 95.0], [105.0, 95.0], [105.0, 105.0], [95.0, 105.0]];
        let circle: Vec<[f64; 2]> = (0..32)
            .map(|k| {
                let a = core::f64::consts::TAU * f64::from(k) / 32.0;
                [0.123 + 5.0 * fmath::cos(a), 0.457 + 5.0 * fmath::sin(a)]
            })
            .collect();
        for near in [&square[..], &circle] {
            let mut far: Vec<[f64; 2]> = near
                .iter()
                .map(|[x, y]| [450_000_000.0 + x, 5_500_000_000.0 + y])
                .collect();
            let area = signed_area(near);
            assert!(area > 75.0);
            let there = signed_area(&far);
            assert!((there - area).abs() < 1e-3, "{there}, not {area}");
            far.reverse();
            let back = signed_area(&far);
            assert!((back + area).abs() < 1e-3, "{back}, not {}", -area);
        }
    }

    /// The same for a ring in space, on each of the three coordinate planes: a 10 mm square
    /// seen from either side.
    #[test]
    fn a_small_ring_far_out_keeps_its_vector_area() {
        let (far, flat) = ([450_000_095.0, 5_500_000_095.0], 1_200_000_000.0);
        let square = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]
            .map(|[x, y]| [far[0] + x, far[1] + y]);
        // the plane's two axes and its normal, a right-handed turn of x, y and z
        for turn in 0..3 {
            let place = |u: f64, v: f64, w: f64| {
                let mut at = [u, v, w];
                at.rotate_right(turn);
                at
            };
            let mut ring = square.map(|[u, v]| Point3::from(place(u, v, flat)));
            let normal = Vec3::from(place(0.0, 0.0, 100.0));
            assert_eq!(vector_area(&ring), normal);
            ring.reverse();
            assert_eq!(vector_area(&ring), -normal);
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
