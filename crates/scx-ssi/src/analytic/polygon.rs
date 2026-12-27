// Written for solidcorex. Apache-2.0.
//! Convex polygons of uv cut to a rectangle or a half plane, for the overlap of two patches.

use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;

/// The convex polygon `poly` cut to the rectangle `e` grown by `slack`.
pub(super) fn clip(poly: &[Point2], e: &Extent2d, slack: f64) -> Vec<Point2> {
    let (lo, hi) = (e.min(), e.max());
    let mut poly = poly.to_vec();
    for (on_y, bound, sign) in [
        (false, lo.x - slack, -1.0),
        (false, hi.x + slack, 1.0),
        (true, lo.y - slack, -1.0),
        (true, hi.y + slack, 1.0),
    ] {
        let side = |p: Point2| sign * (if on_y { p.y } else { p.x } - bound);
        poly = half(&poly, side);
        if poly.is_empty() {
            break;
        }
    }
    poly
}

/// The convex polygon `poly` cut to `side(p) <= 0` (Sutherland and Hodgman's step).
pub(super) fn half(poly: &[Point2], side: impl Fn(Point2) -> f64) -> Vec<Point2> {
    let mut out = Vec::with_capacity(poly.len() + 1);
    for (&p, &q) in poly.iter().zip(poly.iter().cycle().skip(1)) {
        let (fp, fq) = (side(p), side(q));
        if fp <= 0.0 {
            out.push(p);
        }
        if (fp < 0.0 && fq > 0.0) || (fp > 0.0 && fq < 0.0) {
            let t = fp / (fp - fq);
            out.push(p + (q - p) * t);
        }
    }
    out
}

/// `poly` without a vertex equal to the one before it (round the turn).
pub(super) fn dedup(mut poly: Vec<Point2>) -> Vec<Point2> {
    poly.dedup();
    while poly.len() > 1 && poly.first() == poly.last() {
        poly.pop();
    }
    poly
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit() -> Extent2d {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
    }

    /// A triangle over the square's corner is cut along both sides there, a polygon inside is
    /// kept whole, and one apart by more than the slack leaves nothing.
    #[test]
    fn a_polygon_is_cut_to_the_grown_rectangle() {
        let p = |x, y| Point2::new(x, y);
        let over = [p(0.5, 0.5), p(1.5, 0.5), p(0.5, 1.5)];
        assert_eq!(
            clip(&over, &unit(), 0.0),
            [p(0.5, 0.5), p(1.0, 0.5), p(1.0, 1.0), p(0.5, 1.0)]
        );
        let within = [p(0.25, 0.25), p(0.75, 0.25), p(0.5, 0.75)];
        assert_eq!(clip(&within, &unit(), 0.0), within);
        let apart = [p(1.25, 0.0), p(2.0, 0.0), p(1.25, 1.0)];
        assert!(clip(&apart, &unit(), 0.125).is_empty());
        assert!(!clip(&apart, &unit(), 0.25).is_empty());
    }

    /// Equal neighbours become one vertex, the last and the first too.
    #[test]
    fn repeated_vertices_are_dropped_round_the_turn() {
        let p = |x, y| Point2::new(x, y);
        let poly = vec![
            p(0.0, 0.0),
            p(1.0, 0.0),
            p(1.0, 0.0),
            p(0.0, 1.0),
            p(0.0, 0.0),
        ];
        assert_eq!(dedup(poly), [p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0)]);
    }
}
