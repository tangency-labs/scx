// Written for solidcorex. Apache-2.0.
//! [`meeting_sine`]: how steeply a line through a point meets a straight segment. For example, an
//! app that ends a panel at a bend line sets the panel's edge back along itself by the distance
//! wanted square to the bend, divided by this sine.

use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::fmath;
use scx_num::line::nearest_on_segment_2d;
use scx_num::math::unit_2d;
use scx_num::rational::scale_by_pow2;
use scx_num::vector2d::{Point2, Vec2};

/// The sine of the angle between `segment` and the line through `p` along `d`, where `p` lies on
/// `segment`: 1 where they meet squarely, above 0 and at most 1. The length and the sign of `d`
/// and the way `segment` runs make no difference.
///
/// `None` where they don't meet at an angle:
///
/// - `p` is farther than `tol` from the nearest point of `segment`, its ends included. `tol` is a
///   distance in millimetres and has no say in the angle. One below 0, or not a number, puts no
///   point on the segment. An end is asked as it was given, so one of the ends is on the segment
///   at a `tol` of 0 too; between the ends, `tol` has to leave room for the rounding of the
///   coordinates.
/// - `d` runs along `segment`: the angle between them is at most the kernel's parallel angle,
///   [`PARALLEL_ANGLE_RAD`] (half a degree, a sine of 0.0087).
/// - `d` or `segment` has no length, or a coordinate, or the difference of the two ends, is not
///   finite.
///
/// ```
/// use scx_num::vector2d::{Point2, Vec2};
/// use scx_planar::meeting_sine;
///
/// let bend = [Point2::new(1.0, 2.0), Point2::new(11.0, 2.0)];
/// let sine = meeting_sine(bend, Point2::new(3.0, 2.0), Vec2::new(3.0, 4.0), 1e-6);
/// assert!(sine.is_some_and(|s| (s - 0.8).abs() < 1e-15));
/// ```
#[must_use]
pub fn meeting_sine(segment: [Point2; 2], p: Point2, d: Vec2, tol: f64) -> Option<f64> {
    let [start, end] = segment;
    let [ax, ay] = unit_2d([end.x - start.x, end.y - start.y])?;
    let [dx, dy] = unit_2d([d.x, d.y])?;
    // Each is false for a distance or a tolerance that is not a number. The place between the ends
    // is rounded, and not alike from the two of them, so it is measured from both.
    let on = p.is_finite()
        && (p.distance(start) <= tol
            || p.distance(end) <= tol
            || beside(p, start, end, tol)
            || beside(p, end, start, tol));
    // the product of two unit vectors, rounded, may be a hair over 1
    let sine = (ax * dy - ay * dx).abs().min(1.0);
    (on && sine > fmath::sin(PARALLEL_ANGLE_RAD)).then_some(sine)
}

/// Whether the point nearest `p` on the segment, measured from `from`, is between the two ends
/// and within `tol` of `p`.
fn beside(p: Point2, from: Point2, to: Point2, tol: f64) -> bool {
    let along = to - from;
    // The nearest point is worked out with the segment's larger component in [1, 2), or less for
    // a subnormal one, so that its square is in range. A power of two rounds nothing, and only
    // the parameter is taken from there: `tol` stays a distance at the size given.
    let exponent = (along.max_dimension().to_bits() >> 52).cast_signed() - 1023;
    let scaled = |v: Vec2| {
        let by = |x| scale_by_pow2(x, -exponent);
        Point2::new(by(v.x), by(v.y))
    };
    let (_, t) = nearest_on_segment_2d(scaled(p - from), Point2::ORIGIN, scaled(along));
    0.0 < t && t < 1.0 && p.distance(from + along * t) <= tol
}

#[cfg(test)]
mod tests {
    use super::*;

    const TOL: f64 = 1e-6;

    /// The answer for the segment and for it turned round, for `d` and for `-d`, asserted the
    /// same, and with `d` of other lengths.
    fn sine(segment: [Point2; 2], p: Point2, d: Vec2) -> Option<f64> {
        let [a, b] = segment;
        let sine = meeting_sine(segment, p, d, TOL);
        for (segment, d) in [([b, a], d), ([a, b], -d), ([b, a], -d)] {
            assert_eq!(meeting_sine(segment, p, d, TOL), sine, "{segment:?} {d:?}");
        }
        for by in [1e-200, 0.3, 7.0, 1e200] {
            let long = meeting_sine(segment, p, d * by, TOL);
            assert_eq!(long.is_some(), sine.is_some(), "{by}");
            let (long, sine) = (long.unwrap_or(0.0), sine.unwrap_or(0.0));
            assert!((long - sine).abs() <= 1e-15, "{by}: {long} for {sine}");
        }
        sine
    }

    /// The table of #3482, as drawn and with everything turned by 30 degrees.
    #[test]
    fn a_line_meets_a_segment_at_its_angle() {
        let rows = [
            ([3.0, 2.0], [0.0, 1.0], Some(1.0)),
            ([3.0, 2.0], [0.6, 0.8], Some(0.8)),
            ([3.0, 2.0], [1.0, 0.0], None),
            ([3.0, 2.1], [0.0, 1.0], None),
            ([12.0, 2.0], [0.0, 1.0], None),
        ];
        for angle in [0.0, 30.0_f64.to_radians()] {
            let (s, c) = (fmath::sin(angle), fmath::cos(angle));
            let turned = |[x, y]: [f64; 2]| [c * x - s * y, s * x + c * y];
            let point = |p| Point2::from(turned(p));
            let segment = [point([1.0, 2.0]), point([11.0, 2.0])];
            for (p, d, want) in rows {
                let [x, y] = turned(d);
                let got = sine(segment, point(p), Vec2::new(x, y));
                assert_eq!(got.is_some(), want.is_some(), "{p:?} {d:?}: {got:?}");
                let (got, want) = (got.unwrap_or(0.0), want.unwrap_or(0.0));
                assert!((got - want).abs() <= 1e-15, "{p:?} {d:?}: {got}");
            }
        }
    }

    /// The tolerance is a distance, past the ends as beside the segment, whatever its length.
    #[test]
    fn the_tolerance_is_a_distance_from_the_segment() {
        for length in [1e-3, 10.0, 1e5] {
            let segment = [Point2::new(0.0, 0.0), Point2::new(length, 0.0)];
            for (off, on) in [(0.9 * TOL, true), (1.1 * TOL, false)] {
                for p in [
                    Point2::new(0.5 * length, off),
                    Point2::new(-off, 0.0),
                    Point2::new(length + off, 0.0),
                ] {
                    let got = sine(segment, p, Vec2::new(0.0, 1.0));
                    assert_eq!(got.is_some(), on, "{p:?} on {length}");
                }
            }
        }
    }

    /// Whether a line square to the segment on x from `a` to `b` meets it at `p`, asserted the
    /// same with the segment turned round and with everything along y.
    fn meets(a: f64, b: f64, p: [f64; 2], tol: f64) -> bool {
        let at = Point2::new;
        let [x, y] = p;
        let (up, right) = (Vec2::new(0.0, 2.0), Vec2::new(2.0, 0.0));
        let answers = [
            meeting_sine([at(a, 0.0), at(b, 0.0)], at(x, y), up, tol),
            meeting_sine([at(b, 0.0), at(a, 0.0)], at(x, y), up, tol),
            meeting_sine([at(0.0, a), at(0.0, b)], at(y, x), right, tol),
            meeting_sine([at(0.0, b), at(0.0, a)], at(y, x), right, tol),
        ];
        let on = answers[0].is_some();
        let want = on.then_some(1.0);
        assert_eq!(answers, [want; 4], "{a} to {b}, {p:?}, {tol}");
        on
    }

    /// The end is not the start and the difference, which is 5.35e-11 off in the first row.
    #[test]
    fn an_end_is_on_the_segment_whichever_way_it_runs() {
        for (a, b, tol) in [
            (1e6, 0.0001, 0.0),
            (1e6, 0.0001, 1e-12),
            (0.0, 1e200, 1e-5),
            (0.0, 1e-210, 0.0),
            (0.0, f64::MAX, 0.0),
            (0.0, f64::from_bits(1), 0.0),
        ] {
            for end in [a, b] {
                assert!(meets(a, b, [end, 0.0], tol), "{a} to {b} at {end}, {tol}");
            }
        }
        // and off the axes
        let (a, b) = (Point2::new(1e6, 2e6), Point2::new(0.0001, 0.3));
        for (segment, end) in [([a, b], a), ([a, b], b), ([b, a], a), ([b, a], b)] {
            let got = meeting_sine(segment, end, Vec2::new(-2.0, 1.0), 0.0);
            assert!(
                got.is_some_and(|s| s > 0.999),
                "{segment:?} at {end:?}: {got:?}"
            );
        }
        // the start and the difference make 0 here, a whole millimetre past the end
        assert!(!meets(1e20, 1.0, [0.0, 0.0], 0.0));
    }

    /// The tolerance is not scaled with the segment.
    #[test]
    fn a_point_between_the_ends_is_found_at_every_size() {
        let least = f64::from_bits(1);
        for (length, tol) in [
            (1e200, 1e-5),
            (1e308, 1e-5),
            (1e-210, 1e-215),
            (4.0 * least, 0.0),
        ] {
            let middle = 0.5 * length;
            assert!(meets(0.0, length, [middle, 0.0], 0.0), "{length}");
            assert!(meets(0.0, length, [middle, 0.9 * tol], tol), "{length}");
            let off = (1.1 * tol).max(least);
            assert!(!meets(0.0, length, [middle, off], tol), "{length}");
        }
        // a third of the way rounds to the point from one end and beside it from the other
        assert!(meets(0.0, 0.3, [0.1, 0.0], 0.0));
        // a point too far away for the scale of the segment
        assert!(meets(0.0, 1e-210, [1e200, 0.0], 1.1e200));
        assert!(!meets(0.0, 1e-210, [1e200, 0.0], 0.9e200));
    }

    /// Half a degree is the least angle, whatever the tolerance.
    #[test]
    fn a_direction_within_the_parallel_angle_runs_along() {
        let segment = [Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)];
        for (degrees, meets) in [
            (0.49_f64, false),
            (0.51, true),
            (179.49, true),
            (179.51, false),
        ] {
            let a = degrees.to_radians();
            let d = Vec2::new(fmath::cos(a), fmath::sin(a));
            let got = sine(segment, Point2::new(4.0, 0.0), d);
            assert_eq!(got.is_some(), meets, "{degrees}: {got:?}");
        }
    }

    #[test]
    fn what_has_no_direction_or_place_meets_nothing() {
        let (o, up) = (Point2::ORIGIN, Vec2::new(0.0, 1.0));
        let segment = [o, Point2::new(10.0, 0.0)];
        let nan = f64::NAN;
        let (inf, far) = (f64::INFINITY, |x| Point2::new(x, 0.0));
        for got in [
            meeting_sine(segment, o, Vec2::new(0.0, 0.0), TOL),
            meeting_sine([o, o], o, up, TOL),
            meeting_sine(segment, Point2::new(nan, 0.0), up, TOL),
            meeting_sine(segment, o, Vec2::new(nan, 1.0), TOL),
            meeting_sine([o, far(inf)], o, up, TOL),
            meeting_sine([far(inf), o], o, up, TOL),
            meeting_sine(segment, far(inf), up, inf),
            // the difference of the ends is past the largest number
            meeting_sine([far(-1e308), far(1e308)], o, up, TOL),
            meeting_sine(segment, o, up, nan),
            meeting_sine(segment, o, up, -1.0),
        ] {
            assert_eq!(got, None);
        }
    }
}
