// Moved from solidcore `solidcore/crates/solidcore/src/geom/geom_utility/p1.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// (By way of scx-algo `geom/line.rs`, moved here for research 95 B6.)
// Upstream record (verbatim from that file): Upstream: `source/SMLib/src/SmGeomUtility.cpp`,
// `source/SMLib/inc/SmGeomUtility.h`.
// Changes: degenerate cases, and answers that are not finite, give `None` in place of
// `SolidError`s, NaNs and the pin's silent parameter 0; a direction whose squared length
// overflows is measured scaled; a segment with no answer has parameter NaN; the angle to the
// perpendicular is in radians; out-params are tuples. Results unchanged otherwise. The plane
// forms (`*_2d`) are new: the space forms at z = 0, so the same arithmetic to the bit.
//! Points against lines and segments: closest parameters, distances, the angle off square.
//! In scx-num so that every crate (and a backend outside scx) measures them one way;
//! `scx_algo::geom` re-exports them.
//!
//! Upstream: `source/SMLib/src/SmGeomUtility.cpp`, `source/SMLib/inc/SmGeomUtility.h`.
//!
//! A line is a point `p` and a direction `v` of any non-zero length; its parameter `t`
//! names the point `p + t v`. A segment runs from `start` (`t = 0`) to `end` (`t = 1`).
//!
//! | Rust | Upstream |
//! |---|---|
//! | [`line_closest_point`] | `smgu_LineClosestPoint` |
//! | [`line_point_distance`] | `smgu_LinePointDistance` (3d) |
//! | [`segment_point_distance`] | `smgu_SegmentPointDistance` |
//! | [`segment_point_angle_to_perp`] | `smgu_SegmentPointAngleDegToPerp` |
//! | [`line_point_distance_2d`], [`segment_point_distance_2d`] | none: the space forms at z = 0 |
//! | [`nearest_on_segment`], [`nearest_on_run`], [`distance_to_segment`] and the `_2d` forms | none |
//! | [`triangle_point_distance_2d`] | none |
//!
//! Deviations:
//! - A direction with `|v|² < SM_EFF_ZERO_SQ` has no closest point: [`line_closest_point`]
//!   and [`line_point_distance`] give `None` where upstream returns parameter 0 (the
//!   line's "beginning"). A direction with a component not finite has none either. The
//!   segment functions keep upstream's answer for a segment of zero length (its start),
//!   since a point is a fine segment; with an input not finite, or a parameter past
//!   `f64`'s range, the parameter is NaN (upstream's 0 came from the zero-direction
//!   branch).
//! - A direction whose `|v|²` overflows (components past `1e154`) still has a closest
//!   point: the parameter is taken with `v / max |v_i|`. Upstream divides by the infinite
//!   square and answers 0 or NaN. Likewise a distance or an angle whose squares overflow
//!   is taken scaled (upstream answers infinity or NaN), and a parameter or distance that
//!   is not finite is `None`.
//! - `smgu_SegmentPointAngleDegToPerp` returns degrees; [`segment_point_angle_to_perp`]
//!   returns radians (`|angle - π/2|`, from the same `AngleBetween`).

use crate::math::{EFF_ZERO_SQ, HALF_PI};
use crate::vector2d::Point2;
use crate::vector3d::{Point3, Vec3};

/// `d · v / |v|²`: how many `v`s `d` reaches along `v`; `None` when `v` has no direction
/// (`|v|² < SM_EFF_ZERO_SQ`, or a component not finite). If either product overflows,
/// take the projection at `v / max |v_i|`.
#[inline]
fn param_along(d: Vec3, v: Vec3) -> Option<f64> {
    let len_sq = v.length_squared();
    // Keep the direct quotient whenever both it and the square fit.
    let t = d.dot(v) / len_sq;
    if (EFF_ZERO_SQ..f64::INFINITY).contains(&len_sq) && t.is_finite() {
        return Some(t);
    }
    param_along_general(d, v, len_sq)
}

/// [`param_along`] for every `|v|² = len_sq`.
#[cold]
#[inline(never)]
fn param_along_general(d: Vec3, v: Vec3, len_sq: f64) -> Option<f64> {
    // a NaN length has no direction either
    if len_sq.is_nan() || len_sq < EFF_ZERO_SQ {
        return None;
    }
    // The caller already tried the direct quotient. A finite square
    // does not imply a finite numerator when the point is much farther away.
    if !v.is_finite() || !d.is_finite() {
        return None;
    }
    let scale = v.max_dimension();
    let w = v / scale;
    let dot = d.dot(w);
    let t = if dot.is_finite() {
        dot / w.length_squared() / scale
    } else {
        // Each component of w is at most one. Leave room for three terms.
        (d * 0.25).dot(w) / w.length_squared() / scale * 4.0
    };
    t.is_finite().then_some(t)
}

/// `|v|`, taken at `v / max |v_i|` when `|v|²` overflows; infinite only when `|v|` is.
fn length(v: Vec3) -> f64 {
    let len = v.length();
    if len.is_finite() || !v.is_finite() {
        return len;
    }
    v.length_and_unit().map_or(len, |(len, _)| len)
}

/// The parameter of the point of the line (`line_pnt`, `line_vec`) closest to `test_point`
/// (`smgu_LineClosestPoint`); `None` when `line_vec` has no direction or the parameter is
/// not finite.
#[must_use]
#[inline]
pub fn line_closest_point(line_pnt: Point3, line_vec: Vec3, test_point: Point3) -> Option<f64> {
    param_along(test_point - line_pnt, line_vec)
}

/// The distance from `test_point` to the line and the parameter of its closest point
/// (`smgu_LinePointDistance`); `None` when `line_vec` has no direction or an answer is not
/// finite.
#[must_use]
pub fn line_point_distance(
    line_pnt: Point3,
    line_vec: Vec3,
    test_point: Point3,
) -> Option<(f64, f64)> {
    let param = param_along(test_point - line_pnt, line_vec)?;
    let pnt = line_pnt + param * line_vec;
    let distance = length(pnt - test_point);
    distance.is_finite().then_some((distance, param))
}

/// The line parameter nearest `test_point`: 0 for a zero-length segment (its start), NaN
/// when there is no answer (an input not finite, or a parameter past `f64`'s range).
fn line_param(line_start: Point3, line_vec: Vec3, test_point: Point3) -> f64 {
    match line_closest_point(line_start, line_vec, test_point) {
        Some(t) => t,
        // a point is a fine segment: its start
        None if line_vec.is_finite() && line_vec.length_squared() < EFF_ZERO_SQ => 0.0,
        None => f64::NAN,
    }
}

/// The segment parameter in `[0, 1]` nearest `test_point`: [`line_param`], clamped.
fn segment_param(line_start: Point3, line_vec: Vec3, test_point: Point3) -> f64 {
    // `clamp` keeps a NaN, as upstream's two `if`s do.
    line_param(line_start, line_vec, test_point).clamp(0.0, 1.0)
}

/// The distance from `test_point` to the segment and the parameter of its closest point
/// (`smgu_SegmentPointDistance`).
#[must_use]
pub fn segment_point_distance(
    line_start: Point3,
    line_end: Point3,
    test_point: Point3,
) -> (f64, f64) {
    let line_vec = line_end - line_start;
    let param = segment_param(line_start, line_vec, test_point);
    let found_pnt = line_start + param * line_vec;
    (length(found_pnt - test_point), param)
}

/// The point of the segment from `a` to `b` nearest `p`, and its parameter in `[0, 1]`: the foot
/// of `p` on the line, clamped to the ends; `a` for a segment of no length.
///
/// The plain formula, with no care for its range, for the many callers that only compare
/// distances. [`segment_point_distance`] scales a segment whose length squared overflows and
/// gives NaN where there is no answer.
///
/// The point is `a + (b - a) t`. At the parameter 0 that is `a`. At 1 it is `b` but for rounding,
/// each coordinate by up to a unit or two in the last place of the larger of `a`'s and `b`'s: beside
/// an `a` much farther out, `b`'s own digits can be lost. Who needs the end itself takes `b` there.
/// A coordinate that is NaN makes the point or its distance from `p` NaN.
///
/// Where an edge seen along an axis comes nearest to it, `p` is [`Point3::ORIGIN`].
#[must_use]
#[inline]
pub fn nearest_on_segment(p: Point3, a: Point3, b: Point3) -> (Point3, f64) {
    nearest_on_run(p, a, b - a)
}

/// [`nearest_on_segment`] of the segment that runs by `along` from `a`, for a caller that has its
/// way and not its other end: `a + along` would round.
#[must_use]
#[inline]
pub fn nearest_on_run(p: Point3, a: Point3, along: Vec3) -> (Point3, f64) {
    let square = along.dot(along);
    let t = if square > 0.0 {
        ((p - a).dot(along) / square).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (a + along * t, t)
}

/// [`nearest_on_segment`] in the plane.
#[must_use]
#[inline]
pub fn nearest_on_segment_2d(p: Point2, a: Point2, b: Point2) -> (Point2, f64) {
    let along = b - a;
    let square = along.dot(along);
    let t = if square > 0.0 {
        ((p - a).dot(along) / square).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (a + along * t, t)
}

/// The distance from `p` to the segment from `a` to `b`: to the point [`nearest_on_segment`] gives.
/// Its remarks on range and rounding hold here too.
#[must_use]
#[inline]
pub fn distance_to_segment(p: Point3, a: Point3, b: Point3) -> f64 {
    p.distance(nearest_on_segment(p, a, b).0)
}

/// [`distance_to_segment`] in the plane, to the point [`nearest_on_segment_2d`] gives.
#[must_use]
#[inline]
pub fn distance_to_segment_2d(p: Point2, a: Point2, b: Point2) -> f64 {
    p.distance(nearest_on_segment_2d(p, a, b).0)
}

/// The distance from `p` to the triangle `corners` in the plane, whichever way it turns: 0 inside
/// it and on its sides, else the distance to the nearest side ([`distance_to_segment_2d`]).
///
/// A flat triangle is the segment it covers, and one of three equal corners their point.
#[must_use]
pub fn triangle_point_distance_2d(p: Point2, corners: [Point2; 3]) -> f64 {
    let [a, b, c] = corners;
    let sides = [(a, b), (b, c), (c, a)];
    let turns = sides.map(|(from, to)| (to - from).cross(p - from));
    // a point in line with a flat triangle is on the same side of all three, wherever it lies
    // along it: only one within the corners' extent is inside
    let within = |of: fn(Point2) -> f64| {
        let [x, y, z] = corners.map(of);
        (x.min(y).min(z)..=x.max(y).max(z)).contains(&of(p))
    };
    let one_side = turns.iter().all(|&t| t >= 0.0) || turns.iter().all(|&t| t <= 0.0);
    if one_side && within(|q| q.x) && within(|q| q.y) {
        return 0.0;
    }
    sides
        .iter()
        .map(|&(from, to)| distance_to_segment_2d(p, from, to))
        .fold(f64::INFINITY, f64::min)
}

/// How far `test_point` is from square to the segment where it is nearest it
/// (`smgu_SegmentPointAngleDegToPerp`, in radians): `(|angle - π/2|, param)` with `angle`
/// between the segment and the gap from its nearest end to the point. 0 when the point's
/// foot is on the segment, the point is on it, or the angle is undefined.
#[must_use]
pub fn segment_point_angle_to_perp(
    line_start: Point3,
    line_end: Point3,
    test_point: Point3,
) -> (f64, f64) {
    let line_vec = line_end - line_start;
    let param = line_param(line_start, line_vec, test_point);
    if (0.0..=1.0).contains(&param) {
        return (0.0, param);
    }
    let param = param.clamp(0.0, 1.0);
    let seg_cl_pnt = line_start + line_vec * param;
    let vec_to_pnt = test_point - seg_cl_pnt;
    // targetPoint on the segment
    if vec_to_pnt.length_squared() < EFF_ZERO_SQ {
        return (0.0, param);
    }
    // gap/segment angle (0 to pi); undefined only for a point on the line
    let Ok(ang) = vec_to_pnt.angle_between(line_vec) else {
        return (0.0, param);
    };
    ((ang - HALF_PI).abs(), param)
}

/// [`line_point_distance`] in the plane: the space form at z = 0, so the same answer to the
/// bit as for the points lifted there.
#[must_use]
pub fn line_point_distance_2d(
    line_pnt: Point2,
    line_vec: crate::vector2d::Vec2,
    test_point: Point2,
) -> Option<(f64, f64)> {
    line_point_distance(
        lift(line_pnt),
        Vec3::new(line_vec.x, line_vec.y, 0.0),
        lift(test_point),
    )
}

/// [`segment_point_distance`] in the plane: the space form at z = 0, so the same answer to
/// the bit as for the points lifted there.
#[must_use]
pub fn segment_point_distance_2d(
    line_start: Point2,
    line_end: Point2,
    test_point: Point2,
) -> (f64, f64) {
    segment_point_distance(lift(line_start), lift(line_end), lift(test_point))
}

/// The plane point at z = 0 in space.
const fn lift(p: Point2) -> Point3 {
    Point3::new(p.x, p.y, 0.0)
}

/// Where the segments `p` and `q` in space come nearest: the parameter in `[0, 1]` of the
/// nearest point of each (Ericson, *Real-Time Collision Detection* §5.1.9).
///
/// Of parallel segments beside each other many points are nearest: the one nearest the start of
/// `p` is given where the numbers show them parallel. Rounding can hide that, for exactly
/// parallel ones too, and then another of the nearest points is given. A segment whose length squared is no more than the least normal number is its
/// start, at parameter 0.
///
/// The plain formula, as [`nearest_on_segment`]: lengths so large that the product of their
/// squares overflows (1e77 and more), or an end that is not finite, can give NaN.
///
/// The distance between the two points is not a lower bound on the distance of the segments.
/// Where they are parallel to within some 1e-7 rad and not exactly so, rounding can move the two
/// points far along them and leave them farther apart than the nearest: by 2e-8 of the shorter
/// length in what was measured, a thousandth for two of length 1e5.
#[must_use]
pub fn nearest_on_segments([p0, p1]: [Point3; 2], [q0, q1]: [Point3; 2]) -> [f64; 2] {
    let (d1, d2, r) = (p1 - p0, q1 - q0, p0 - q0);
    let (a, e, f) = (d1.dot(d1), d2.dot(d2), d2.dot(r));
    let (b, c) = (d1.dot(d2), d1.dot(r));
    match [a, e].map(|square| square <= f64::MIN_POSITIVE) {
        [true, true] => [0.0, 0.0],
        [true, false] => [0.0, (f / e).clamp(0.0, 1.0)],
        [false, true] => [(-c / a).clamp(0.0, 1.0), 0.0],
        [false, false] => {
            let det = a * e - b * b;
            let s = if det > 0.0 {
                ((b * f - c * e) / det).clamp(0.0, 1.0)
            } else {
                0.0
            };
            // the point of `q` nearest that one; past an end of `q`, the end, and the point of
            // `p` nearest it
            let t = (b * s + f) / e;
            if t < 0.0 {
                [(-c / a).clamp(0.0, 1.0), 0.0]
            } else if t > 1.0 {
                [((b - c) / a).clamp(0.0, 1.0), 1.0]
            } else {
                [s, t]
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vector2d::Vec2;

    #[test]
    fn the_angle_at_the_nearest_end_is_independent_of_segment_size() {
        for s in [1.0, 1e77, 1e78, 1e100, 1e150, 1e155] {
            let start = Point3::ORIGIN;
            let end = Point3::new(s, 0.0, 0.0);
            let point = Point3::new(2.0 * s, s, 0.0);
            let (angle, t) = segment_point_angle_to_perp(start, end, point);
            assert_eq!(t, 1.0);
            assert!(
                (angle - HALF_PI / 2.0).abs() <= 2.0 * f64::EPSILON,
                "{s} {angle}"
            );
        }
    }

    #[test]
    fn a_finite_segment_square_can_still_have_an_overflowing_projection() {
        let a = Point3::ORIGIN;
        let b = Point3::new(1e150, 0.0, 0.0);
        let q = Point3::new(1e159, 1e159, 0.0);
        let (angle, t) = segment_point_angle_to_perp(a, b, q);
        assert_eq!(t, 1.0);
        // The gap is measured from the far endpoint, not the origin.
        let want = crate::fmath::atan2(q.x - b.x, q.y);
        assert!((angle - want).abs() <= 2.0 * f64::EPSILON);
        let diagonal = Vec3::new(1e150, 1e150, 0.0);
        let far = Point3::new(1e308, 1e308, 0.0);
        assert_eq!(line_closest_point(a, diagonal, far), Some(1e308 / 1e150));
    }

    #[test]
    fn a_diagonal_projection_can_be_longer_than_the_largest_double() {
        let m = f64::MAX;
        let q = Point3::new(-m, -m, -m);
        assert_eq!(
            line_closest_point(Point3::ORIGIN, Vec3::new(2.0, 2.0, 2.0), q),
            Some(-m / 2.0)
        );
        assert_eq!(
            line_point_distance(Point3::ORIGIN, Vec3::new(-m, -m, -m), q),
            Some((0.0, 1.0))
        );
    }

    #[test]
    fn the_nearest_of_a_segment_is_its_foot_or_an_end() {
        let (a, b) = (Point3::new(1.0, 0.0, 0.0), Point3::new(5.0, 0.0, 0.0));
        for (p, x, t) in [
            (Point3::new(2.0, 3.0, 4.0), 2.0, 0.25),
            (Point3::new(-7.0, 1.0, 0.0), 1.0, 0.0),
            (Point3::new(9.0, 0.0, 2.0), 5.0, 1.0),
        ] {
            assert_eq!(nearest_on_segment(p, a, b), (Point3::new(x, 0.0, 0.0), t));
            let (p, a, b) = (
                Point2::new(p.x, p.y),
                Point2::new(a.x, 0.0),
                Point2::new(b.x, 0.0),
            );
            assert_eq!(nearest_on_segment_2d(p, a, b), (Point2::new(x, 0.0), t));
        }
        // A segment of no length is its start.
        assert_eq!(nearest_on_segment(b, a, a), (a, 0.0));
    }

    /// Segments of several lengths and places, some of no length, and points about them.
    fn segments_and_points() -> impl Iterator<Item = [Point3; 3]> {
        let places = [0.0, -0.0, 0.1, 0.7, -3.3, 1e3 + 0.1, -2e5, 1e-9];
        let n = places.len();
        let at = move |i: usize| {
            let c = |k: usize| places.get(k % n).copied().unwrap_or_default();
            Point3::new(c(i), c(i / n), c(i / 3 + 1))
        };
        (0..n * n).flat_map(move |i| (0..n * n).map(move |j| [at(i * 5 + j), at(i), at(j)]))
    }

    #[test]
    fn the_distance_to_a_segment_is_that_to_its_nearest_point() {
        let flat = |q: Point3| Point2::new(q.x, q.y);
        for [p, a, b] in segments_and_points() {
            let (near, t) = nearest_on_segment(p, a, b);
            assert!((0.0..=1.0).contains(&t), "{p:?} {a:?} {b:?}: {t}");
            let d = distance_to_segment(p, a, b);
            assert_eq!(d, p.distance(near));
            // no farther than either end, to rounding
            let size = [p, a, b].iter().map(|q| q.to_vec().length()).sum::<f64>();
            assert!(d <= p.distance(a).min(p.distance(b)) + 8.0 * f64::EPSILON * size);
            // the careful form differs only for a segment it takes for a point
            if a.distance(b) >= 1e-12 {
                assert_eq!(segment_point_distance(a, b, p), (d, t));
            }
            let (p, a, b) = (flat(p), flat(a), flat(b));
            let near = nearest_on_segment_2d(p, a, b).0;
            assert_eq!(distance_to_segment_2d(p, a, b), p.distance(near));
        }
    }

    #[test]
    fn a_segment_given_by_its_way_is_the_same_segment() {
        for [p, a, b] in segments_and_points() {
            assert_eq!(nearest_on_run(p, a, b - a), nearest_on_segment(p, a, b));
        }
        let (a, along) = (Point3::new(1.0, 2.0, 3.0), Vec3::new(0.0, 4.0, 0.0));
        let p = Point3::new(6.0, 5.0, 3.0);
        assert_eq!(
            nearest_on_run(p, a, along),
            (Point3::new(1.0, 5.0, 3.0), 0.75)
        );
        assert_eq!(nearest_on_run(p, a, Vec3::ZERO), (a, 0.0));
    }

    #[test]
    fn the_start_is_met_exactly_and_the_end_to_rounding() {
        // 0.7 + (0.1 - 0.7) is not 0.1
        let (a, b) = (Point3::new(0.7, 0.0, 0.0), Point3::new(0.1, 0.0, 0.0));
        assert_eq!(nearest_on_segment(a, a, b), (a, 0.0));
        let (near, t) = nearest_on_segment(b, a, b);
        assert_eq!(t, 1.0);
        assert!(near != b && near.distance(b) <= 0.7 * f64::EPSILON);
        for [_, a, b] in segments_and_points() {
            assert_eq!(distance_to_segment(a, a, b), 0.0);
            let size = a.to_vec().length() + b.to_vec().length();
            assert!(distance_to_segment(b, a, b) <= 2.0 * f64::EPSILON * size);
        }
    }

    #[test]
    fn a_coordinate_that_is_nan_makes_the_distance_nan() {
        let good = [
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(-4.0, 0.5, 0.0),
            Point3::new(3.0, 3.0, 0.0),
        ];
        for k in 0..good.len() {
            let mut bad = good;
            if let Some(q) = bad.get_mut(k) {
                q.y = f64::NAN;
            }
            let [p, a, b] = bad;
            assert!(distance_to_segment(p, a, b).is_nan(), "{k}");
            let [p, a, b] = bad.map(|q| Point2::new(q.x, q.y));
            assert!(distance_to_segment_2d(p, a, b).is_nan(), "{k}");
        }
    }

    /// Every two segments with ends on a small grid, those of no length and the parallel ones
    /// too. The distance is convex in the two parameters, so a pair is nearest just when neither
    /// point can come nearer along its own segment.
    #[test]
    fn no_point_of_two_segments_can_come_nearer_than_the_nearest() {
        let at = |k: u32| f64::from(k % 3);
        let grid: Vec<Point3> = (0..27)
            .map(|k| Point3::new(at(k), at(k / 3), at(k / 9)))
            .collect();
        // whether no step from `x` within `[0, 1]` comes nearer, `slope` being how fast half
        // the squared distance grows there
        let stays = |x: f64, slope: f64| {
            (0.0..=1.0).contains(&x)
                && (slope >= -1e-13 || x == 1.0)
                && (slope <= 1e-13 || x == 0.0)
        };
        for &p0 in &grid {
            for &p1 in &grid {
                for &q0 in &grid {
                    for &q1 in &grid {
                        let [s, t] = nearest_on_segments([p0, p1], [q0, q1]);
                        let (along_p, along_q) = (p1 - p0, q1 - q0);
                        let gap = (p0 + along_p * s) - (q0 + along_q * t);
                        assert!(
                            stays(s, gap.dot(along_p)) && stays(t, -gap.dot(along_q)),
                            "{p0:?} {p1:?} {q0:?} {q1:?}: {s} {t}"
                        );
                    }
                }
            }
        }
    }

    /// `q` runs along `p`, three times as long, and the numbers don't show it: any of the nearest
    /// points may be given, at the right distance.
    #[test]
    fn parallel_segments_that_rounding_hides_are_read_at_their_distance() {
        let u = Vec3::new(58_843_428.0, 264_112_995.0, 0.0) * (1.0 / 1_048_576.0);
        let up = Point3::new(0.0, 0.0, 2.0);
        let (p0, q0) = (Point3::new(0.0, 0.0, 0.0), up - u * (1.0 / 3.0));
        let [s, t] = nearest_on_segments([p0, p0 + u], [q0, q0 + u * 3.0]);
        assert!((0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t));
        let apart = (p0 + u * s).distance(q0 + u * 3.0 * t);
        assert!((apart - 2.0).abs() < 1e-12, "{s} {t}: {apart}");
    }

    /// All but parallel segments, from 1e-5 to 1e5 long, at the origin and far from it: the two
    /// points are no farther apart than the nearest of the four ends is from the other segment,
    /// but for 3e-8 of the length and what the coordinates round.
    #[test]
    fn all_but_parallel_segments_are_read_a_little_too_far_apart_at_most() {
        for length in [1e-5, 1e-2, 1.0, 1e2, 1e5] {
            for far in [0.0, 1e5] {
                for tilt in [0.0, 1e-12, 1e-9, 3e-9, 1e-8, 2e-8, 1e-7, 1e-6, 1e-4] {
                    for k in 0..64_u32 {
                        let part = |m: u32| f64::from(k * m % 64) / 64.0;
                        let along = Vec3::new(0.48, 0.6, 0.64);
                        let side = Vec3::new(0.8, 0.0, -0.6);
                        let p0 = Point3::new(far, -far, far);
                        let q0 = p0
                            + along * (length * (2.0 * part(5) - 1.0))
                            + side * (length * part(11));
                        let way = if k % 2 == 0 { 1.0 } else { -1.0 };
                        let turn = tilt * (2.0 * part(23) - 1.0);
                        let p = [p0, p0 + along * length];
                        let q = [
                            q0,
                            q0 + (along + side * turn) * (way * length * (0.2 + part(37))),
                        ];
                        let [s, t] = nearest_on_segments(p, q);
                        let got = (p[0] + (p[1] - p[0]) * s).distance(q[0] + (q[1] - q[0]) * t);
                        let ends = [
                            nearest_on_segment(p[0], q[0], q[1]).0.distance(p[0]),
                            nearest_on_segment(p[1], q[0], q[1]).0.distance(p[1]),
                            nearest_on_segment(q[0], p[0], p[1]).0.distance(q[0]),
                            nearest_on_segment(q[1], p[0], p[1]).0.distance(q[1]),
                        ];
                        let least = ends.into_iter().fold(f64::INFINITY, f64::min);
                        assert!(
                            got <= least + 3e-8 * length + 1e-15 * (far + length),
                            "{length} {far} {tilt} {k}: {got} {least}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn two_segments_side_by_side_are_nearest_at_the_first_place_along_the_first() {
        let x = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let p = [x(0.0, 0.0), x(4.0, 0.0)];
        for (q, want) in [
            ([x(1.0, 2.0), x(3.0, 2.0)], [0.25, 0.0]),
            ([x(3.0, 2.0), x(1.0, 2.0)], [0.25, 1.0]),
            ([x(-1.0, 2.0), x(1.0, 2.0)], [0.0, 0.5]),
            // in line with it, past its end
            ([x(6.0, 0.0), x(8.0, 0.0)], [1.0, 0.0]),
            // of no length
            ([x(1.0, 2.0), x(1.0, 2.0)], [0.25, 0.0]),
        ] {
            assert_eq!(nearest_on_segments(p, q), want, "{q:?}");
        }
        assert_eq!(nearest_on_segments([p[0]; 2], [p[1]; 2]), [0.0, 0.0]);
        // one whose squared length is 0 in numbers
        let (long, short) = ([x(-1.0, 2.0), x(3.0, 2.0)], [x(0.0, 0.0), x(1e-170, 0.0)]);
        assert_eq!(nearest_on_segments(long, short), [0.25, 0.0]);
    }

    #[test]
    fn a_triangle_is_as_far_as_its_nearest_side_and_0_inside() {
        let at = Point2::new;
        let [a, b, c] = [at(0.0, 0.0), at(4.0, 0.0), at(0.0, 3.0)];
        for corners in [[a, b, c], [c, b, a], [b, c, a]] {
            for (p, want) in [
                (at(1.0, 1.0), 0.0),
                (at(2.0, 0.0), 0.0),
                (a, 0.0),
                (at(2.0, -1.5), 1.5),
                (at(-3.0, -4.0), 5.0),
                (at(7.0, -4.0), 5.0),
                // off the long side by a unit of its normal (3, 4) / 5
                (at(2.6, 2.3), 1.0),
            ] {
                let got = triangle_point_distance_2d(p, corners);
                assert!((got - want).abs() <= 1e-15, "{p:?}: {got} against {want}");
            }
        }
    }

    #[test]
    fn a_flat_triangle_is_the_segment_it_covers() {
        let at = Point2::new;
        let along = |t: f64| at(3.0 * t, 4.0 * t);
        for flat in [
            [along(0.0), along(1.0), along(2.0)],
            [along(1.0), along(0.0), along(2.0)],
            [along(0.0), along(2.0), along(2.0)],
        ] {
            // in line with it: past either end, and on it
            assert_eq!(triangle_point_distance_2d(along(3.0), flat), 5.0);
            assert_eq!(triangle_point_distance_2d(along(-2.0), flat), 10.0);
            assert_eq!(triangle_point_distance_2d(along(0.5), flat), 0.0);
            // beside its middle, square to it
            assert_eq!(triangle_point_distance_2d(at(-1.0, 7.0), flat), 5.0);
        }
        assert_eq!(
            triangle_point_distance_2d(along(1.0), [Point2::ORIGIN; 3]),
            5.0
        );
    }

    #[test]
    fn plane_forms_are_the_space_forms_at_z_zero() {
        let (a, b) = (Point2::new(1.0, 1.0), Point2::new(4.0, 5.0));
        for q in [
            Point2::new(0.0, 3.0),
            Point2::new(-1.0, -1.0),
            Point2::new(9.0, 2.0),
            Point2::new(2.5, 3.0),
        ] {
            let flat = segment_point_distance_2d(a, b, q);
            let space = segment_point_distance(lift(a), lift(b), lift(q));
            assert_eq!(flat, space);
            let line = line_point_distance_2d(a, b - a, q).unwrap();
            assert_eq!(
                Some(line),
                line_point_distance(lift(a), lift(b) - lift(a), lift(q))
            );
        }
        // Past an end, the distance is to that end; beside the segment, the perpendicular.
        assert_eq!(
            segment_point_distance_2d(a, b, Point2::new(-2.0, -3.0)),
            (5.0, 0.0)
        );
        let (d, t) = segment_point_distance_2d(a, b, Point2::new(-3.0, 4.0));
        assert!((d - 5.0).abs() < 1e-15 && t == 0.0);
        let (d, t) =
            segment_point_distance_2d(Point2::ORIGIN, Point2::new(4.0, 0.0), Point2::new(1.0, 2.0));
        assert_eq!((d, t), (2.0, 0.25));
        // A segment of no length is its start.
        assert_eq!(
            segment_point_distance_2d(a, a, Point2::new(4.0, 5.0)),
            (5.0, 0.0)
        );
        assert!(line_point_distance_2d(a, Vec2::ZERO, b).is_none());
    }
}
