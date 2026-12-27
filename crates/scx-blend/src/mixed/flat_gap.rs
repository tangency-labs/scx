// Written for solidcorex. Apache-2.0.
//! The gap between two convex hulls of points in one plane, the contact decided exactly
//! (row `PF5994`): what a set-back corner's spring needs to be shown clear of the rest of its
//! face ([`super::convex_nxn`]).
//!
//! A Bezier or B-spline with positive weights lies in the hull of its control points, so two
//! hulls apart hold their curves apart, whatever the degree. Whether the hulls meet is a
//! question of orientations alone, taken by the exact predicate ([`orient2d`]) on the points
//! seen along the axis nearest the plane's normal: dropping one coordinate rounds nothing and
//! keeps a plane's order (up to one mirror), so segments that nearly run alike are decided
//! like any others. The points themselves are the plane's to rounding only; a contact that
//! rounding could hide leaves a gap of that rounding, which a caller asks to be above its
//! body's accuracy.

use core::cmp::Ordering;

use scx_num::predicates::orient2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

/// The coordinate a plane is seen along: its unit normal's largest.
#[derive(Debug, Clone, Copy)]
struct Seen {
    axis: usize,
}

impl Seen {
    fn along(n: Vec3) -> Self {
        let [x, y, z] = [n.x.abs(), n.y.abs(), n.z.abs()];
        let axis = if x > y && x > z {
            0
        } else if y > z {
            1
        } else {
            2
        };
        Self { axis }
    }

    const fn at(self, p: Point3) -> Point2 {
        match self.axis {
            0 => Point2::new(p.y, p.z),
            1 => Point2::new(p.z, p.x),
            _ => Point2::new(p.x, p.y),
        }
    }

    fn turn(self, a: Point3, b: Point3, c: Point3) -> Ordering {
        orient2d(self.at(a), self.at(b), self.at(c))
    }
}

/// The least distance between the hull of `p` and the hull of `q`, both in one plane of unit
/// normal `n`: exactly zero where they share a point, one inside the other included; else the
/// least from a corner of one to an edge of the other, in floating point. `None` where it is
/// not decided: no points, or one not finite.
///
/// Work: `O(m log m)` for the hulls of `m` points, the product of the hulls' sizes for the
/// contacts.
pub(super) fn hull_gap(p: &[Point3], q: &[Point3], n: Vec3) -> Option<f64> {
    let finite = |x: &Point3| x.x.is_finite() && x.y.is_finite() && x.z.is_finite();
    if p.is_empty() || q.is_empty() || !p.iter().chain(q).all(finite) {
        return None;
    }
    let seen = Seen::along(n);
    let (p, q) = (hull(p, seen), hull(q, seen));
    if p.iter().any(|&x| holds(&q, x, seen)) || q.iter().any(|&x| holds(&p, x, seen)) {
        return Some(0.0);
    }
    let mut least = f64::INFINITY;
    for s in sides(&p) {
        for t in sides(&q) {
            if cross(s, t, seen) {
                return Some(0.0);
            }
            for x in s {
                least = least.min(to_segment(x, t));
            }
            for x in t {
                least = least.min(to_segment(x, s));
            }
        }
    }
    least.is_finite().then_some(least)
}

/// `points`' hull seen as `seen`: its corners counterclockwise, no three on a line; the two
/// ends where all are on one line, the one point where they are one (Andrew's chain).
fn hull(points: &[Point3], seen: Seen) -> Vec<Point3> {
    let order = |a: &Point3, b: &Point3| {
        let (a, b) = (seen.at(*a), seen.at(*b));
        a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y))
    };
    let mut sorted = points.to_vec();
    sorted.sort_by(order);
    sorted.dedup_by(|a, b| seen.at(*a) == seen.at(*b));
    if sorted.len() < 3 {
        return sorted;
    }
    let chain = |points: &mut dyn Iterator<Item = &Point3>| {
        let mut half: Vec<Point3> = Vec::new();
        for &x in points {
            while let [.., a, b] = half.as_slice()
                && seen.turn(*a, *b, x) != Ordering::Greater
            {
                half.pop();
            }
            half.push(x);
        }
        // its last point is the other half's first
        half.pop();
        half
    };
    let mut out = chain(&mut sorted.iter());
    out.extend(chain(&mut sorted.iter().rev()));
    out
}

/// The hull's sides: none missing for a segment (its one side, twice) or a point (the point).
fn sides(hull: &[Point3]) -> impl Iterator<Item = [Point3; 2]> {
    hull.iter()
        .zip(hull.iter().cycle().skip(1))
        .map(|(&a, &b)| [a, b])
}

/// Whether `x` lies in the hull (counterclockwise corners), its boundary included. A hull
/// without an inside holds nothing: its sides are met by [`cross`].
fn holds(hull: &[Point3], x: Point3, seen: Seen) -> bool {
    hull.len() > 2 && sides(hull).all(|[a, b]| seen.turn(a, b, x) != Ordering::Less)
}

/// Whether segments `s` and `t` share a point, an end or a shared stretch included; either
/// may be a point.
fn cross([a, b]: [Point3; 2], [c, d]: [Point3; 2], seen: Seen) -> bool {
    let (ab, cd) = (
        [seen.turn(a, b, c), seen.turn(a, b, d)],
        [seen.turn(c, d, a), seen.turn(c, d, b)],
    );
    if [ab, cd].concat().iter().all(|&o| o == Ordering::Equal) {
        // all on one line: their boxes meet
        let [a, b, c, d] = [a, b, c, d].map(|x| seen.at(x));
        let meet = |a: f64, b: f64, c: f64, d: f64| a.min(b) <= c.max(d) && c.min(d) <= a.max(b);
        return meet(a.x, b.x, c.x, d.x) && meet(a.y, b.y, c.y, d.y);
    }
    let split = |[x, y]: [Ordering; 2]| x == Ordering::Equal || x != y;
    split(ab) && split(cd)
}

/// The distance from `p` to the segment from `x` to `y`.
fn to_segment(p: Point3, [x, y]: [Point3; 2]) -> f64 {
    p.distance(scx_num::line::nearest_on_segment(p, x, y).0)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use super::*;

    const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

    /// `p` in z = 0.
    fn z0<const N: usize>(p: [[f64; 2]; N]) -> [Point3; N] {
        p.map(|[x, y]| Point3::new(x, y, 0.0))
    }

    /// The gap in either order, asserted the same.
    fn gap(p: &[Point3], q: &[Point3]) -> f64 {
        let (a, b) = (hull_gap(p, q, UP).unwrap(), hull_gap(q, p, UP).unwrap());
        assert_eq!(a.to_bits(), b.to_bits(), "{a} against {b}");
        a
    }

    /// One triangle strictly inside the other meets it, in either order (t2 1221zzTZ: the
    /// sides never cross, and only one of the two holds the other's corners).
    #[test]
    fn a_hull_inside_the_other_meets_it() {
        let t = z0([[1.0, 1.0], [2.0, 1.0], [1.0, 2.0]]);
        let u = z0([[0.0, 0.0], [5.0, 0.0], [0.0, 5.0]]);
        assert_eq!(gap(&t, &u), 0.0);
    }

    /// A cubic's middle (0.5, 0.75) lies outside both triangles of its chord and one inner
    /// control (t2 1221zzTZ); the hull of all four holds it. A triangle beside the hull is its
    /// distance off.
    #[test]
    fn a_cubic_is_held_by_all_its_controls() {
        let c = z0([[0.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, 0.0]]);
        let on = z0([[0.49, 0.74], [0.51, 0.74], [0.5, 0.76]]);
        assert_eq!(gap(&c, &on), 0.0);
        let off = z0([[1.25, 0.5], [2.0, 0.0], [2.0, 1.0]]);
        assert_eq!(gap(&c, &off), 0.25);
    }

    /// A segment through a sliver, entering by its base and leaving by its slope, its cross
    /// products with both under 1e-9 of their lengths' product (t2 1221zzTZ): a contact. Moved
    /// down clear of it, still as near parallel: the closed form's distance, from the corner
    /// (0, 0) to the line of slope 3e-10.
    #[test]
    fn segments_that_nearly_run_alike_are_decided() {
        let t = z0([[0.0, 0.0], [1e6, 0.0], [0.0, 0.0004]]);
        let s = z0([[-1e6, -0.000_35], [2e6, 0.000_55]]);
        assert_eq!(gap(&t, &s), 0.0);
        let low = z0([[-1e6, -3.200_35], [2e6, -3.199_45]]);
        // the line at x = 1e6, the triangle's nearest corner
        assert!(
            (gap(&t, &low) - 3.199_75).abs() <= 1e-9,
            "{}",
            gap(&t, &low)
        );
    }

    /// Segments and points: on one line apart, touching at an end, crossing, a point on a side
    /// and off it.
    #[test]
    fn segments_and_points() {
        let s = z0([[0.0, 0.0], [2.0, 2.0]]);
        assert_eq!(gap(&s, &z0([[3.0, 2.0], [4.0, 2.0]])), 1.0);
        assert_eq!(gap(&s, &z0([[2.0, 2.0], [5.0, 0.0]])), 0.0);
        assert_eq!(gap(&s, &z0([[1.0, 1.0], [3.0, 3.0]])), 0.0);
        assert_eq!(gap(&s, &z0([[5.0, 6.0], [8.0, 10.0]])), 5.0);
        assert_eq!(gap(&s, &z0([[0.0, 2.0], [2.0, 0.0]])), 0.0);
        assert_eq!(gap(&s, &z0([[1.0, 1.0]])), 0.0);
        assert_eq!(gap(&s, &z0([[2.0, 5.0]])), 3.0);
        assert_eq!(gap(&z0([[0.0, 0.0]]), &z0([[3.0, 4.0]])), 5.0);
    }

    /// The same answers whichever axis the plane is seen along and either way it faces; an
    /// input with a coordinate not finite, or none, is not decided.
    #[test]
    fn every_plane_and_the_undecided() {
        let t = [[1.0, 1.0], [2.0, 1.0], [1.0, 2.0]];
        let u = [[0.0, 0.0], [5.0, 0.0], [0.0, 5.0]];
        let far = [[7.0, 0.0], [9.0, 0.0], [9.0, 3.0]];
        for axis in 0..3 {
            let put = |[a, b]: [f64; 2]| match axis {
                0 => Point3::new(0.0, a, b),
                1 => Point3::new(a, 0.0, b),
                _ => Point3::new(a, b, 0.0),
            };
            for way in [1.0, -1.0] {
                let mut n = [0.0; 3];
                n[axis] = way;
                let n = Vec3::new(n[0], n[1], n[2]);
                assert_eq!(hull_gap(&t.map(put), &u.map(put), n), Some(0.0));
                assert_eq!(hull_gap(&u.map(put), &t.map(put), n), Some(0.0));
                assert_eq!(hull_gap(&u.map(put), &far.map(put), n), Some(2.0));
            }
        }
        assert_eq!(hull_gap(&[], &z0(t), UP), None);
        assert_eq!(hull_gap(&z0([[f64::NAN, 0.0]]), &z0(t), UP), None);
    }
}
