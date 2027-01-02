// Written for solidcorex. Apache-2.0.
//! [`stretches_left`]: what is left of a straight side when segments on the same line are taken
//! out of it. For example, an app cuts slits along a side and asks which stretches of it still
//! stand.

use scx_num::math::unit_2d;
use scx_num::vector2d::{Point2, Vec2};

/// The stretches of the segment `side` that none of `taken` covers, in order from its start to
/// its end, each running as `side` does. An end of `side` that is left is given back as it came.
///
/// A segment of `taken` may run either way and past the ends of `side`. Everything is measured in
/// millimetres along `side`, and `tol` says which lengths are none:
///
/// - A segment with an end farther than `tol` from the line of `side`, or not finite, isn't on
///   the line and takes nothing away.
/// - A stretch shorter than `tol` is left out of the answer, so what is taken on both sides of it
///   is one piece. A `side` shorter than `tol`, of no length or not finite has no stretches.
/// - A piece taken out of `side` that is itself shorter than `tol` takes nothing away: its two
///   ends are one place, and the side doesn't part there. This is asked last, of the pieces that
///   are left once those with less than `tol` between them are one. So segments shorter than
///   `tol`, or of no length, take nothing alone and can take a piece together: with a `tol` of 1,
///   points at 1, 1.75 and 2.5 take what lies between 1 and 2.5.
///
/// A `tol` below 0, or not a number, is no tolerance: nothing is on the line, and the whole side
/// is left.
///
/// Work: `O(n log n)` for `n` segments.
///
/// ```
/// use scx_num::vector2d::Point2;
/// use scx_planar::stretches_left;
///
/// let on_x = |from, to| [Point2::new(from, 0.0), Point2::new(to, 0.0)];
/// let left = stretches_left(on_x(0.0, 10.0), &[on_x(1.0, 4.0), on_x(6.0, 3.0)], 1e-6);
/// assert_eq!(left, [on_x(0.0, 1.0), on_x(6.0, 10.0)]);
/// ```
#[must_use]
pub fn stretches_left(side: [Point2; 2], taken: &[[Point2; 2]], tol: f64) -> Vec<[Point2; 2]> {
    let [start, end] = side;
    let Some([x, y]) = unit_2d([end.x - start.x, end.y - start.y]) else {
        return Vec::new();
    };
    let way = Vec2::new(x, y);
    let length = (end - start).dot(way);
    // whether a length counts; every one does for a tolerance that is not a number
    let counts = |l: f64| l > 0.0 && (l >= tol || tol.is_nan());
    // Where a segment on the line lies along the side, from low to high, inside the side.
    let along = |ends: &[Point2; 2]| {
        let [a, b] = ends.map(|p| p - start);
        // a number that is not one is not within the tolerance
        let on = |v: Vec2| v.dot(way).is_finite() && way.cross(v).abs() <= tol;
        let (a, b) = (on(a) && on(b)).then(|| (a.dot(way), b.dot(way)))?;
        let (low, high) = (a.min(b).max(0.0), a.max(b).min(length));
        (low <= high).then_some([low, high])
    };
    let mut spans: Vec<[f64; 2]> = taken.iter().filter_map(along).collect();
    spans.sort_by(|a, b| a[0].total_cmp(&b[0]));
    // The pieces taken: spans with no stretch between them are one piece.
    let mut pieces: Vec<[f64; 2]> = Vec::new();
    for [low, high] in spans {
        match pieces.last_mut() {
            Some([_, last]) if !counts(low - *last) => *last = last.max(high),
            _ => pieces.push([low, high]),
        }
    }
    pieces.retain(|[low, high]| counts(high - low));

    let place = |t: f64| {
        if t <= 0.0 {
            start
        } else if t >= length {
            end
        } else {
            start + way * t
        }
    };
    let mut left = Vec::with_capacity(pieces.len() + 1);
    let mut from = 0.0;
    for [low, high] in pieces.into_iter().chain([[length, length]]) {
        if counts(low - from) {
            left.push([place(from), place(low)]);
        }
        from = high;
    }
    left
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    type Spans = Vec<[f64; 2]>;
    /// The side's length, what is taken, the tolerance and what is left.
    type Row<'a> = (f64, &'a [[f64; 2]], f64, &'a [[f64; 2]]);

    /// What is left of `[0, length]` along x turned by `angle` and moved to `to`, read back as
    /// distances along the side.
    fn left_at(length: f64, taken: &[[f64; 2]], tol: f64, (angle, to): (f64, Point2)) -> Spans {
        let way = Vec2::new(scx_num::fmath::cos(angle), scx_num::fmath::sin(angle));
        let on = |[a, b]: [f64; 2]| [to + way * a, to + way * b];
        let taken: Vec<_> = taken.iter().map(|&t| on(t)).collect();
        stretches_left(on([0.0, length]), &taken, tol)
            .into_iter()
            .map(|s| s.map(|p| (p - to).dot(way)))
            .collect()
    }

    fn as_given() -> (f64, Point2) {
        (0.0, Point2::ORIGIN)
    }

    /// The table of #3481, as drawn, and turned by 30 degrees and moved to (1000, 500).
    #[test]
    fn what_is_taken_out_leaves_the_rest() {
        let turned = (30.0_f64.to_radians(), Point2::new(1000.0, 500.0));
        let rows: [Row<'_>; 7] = [
            (10.0, &[[3.0, -1.0]], 1e-6, &[[3.0, 10.0]]),
            (10.0, &[[7.0, 11.0]], 1e-6, &[[0.0, 7.0]]),
            (10.0, &[[8.0, 2.0]], 1e-6, &[[0.0, 2.0], [8.0, 10.0]]),
            (
                10.0,
                &[[1.0, 4.0], [3.0, 6.0]],
                1e-6,
                &[[0.0, 1.0], [6.0, 10.0]],
            ),
            (10.0, &[], 1e-6, &[[0.0, 10.0]]),
            (10.0, &[[-1.0, 11.0]], 1e-6, &[]),
            (1000.0, &[[5e-7, 1000.0]], 1e-7, &[[0.0, 5e-7]]),
        ];
        for (length, taken, tol, want) in rows {
            assert_eq!(left_at(length, taken, tol, as_given()), want, "{taken:?}");
            let got = left_at(length, taken, tol, turned);
            assert_eq!(got.len(), want.len(), "{taken:?}: {got:?}");
            for (got, want) in got.iter().flatten().zip(want.iter().flatten()) {
                assert!((got - want).abs() <= 1e-11, "{taken:?}: {got} for {want}");
            }
        }
    }

    /// A segment beside the line or across it, at more than the tolerance, changes nothing; one
    /// beside it within the tolerance is on it.
    #[test]
    fn a_segment_off_the_line_takes_nothing() {
        let p = Point2::new;
        let side = [p(0.0, 0.0), p(10.0, 0.0)];
        let nan = f64::NAN;
        for off in [
            [p(2.0, 1.1e-6), p(5.0, 1.1e-6)],
            [p(2.0, 0.0), p(5.0, -1.1e-6)],
            [p(5.0, -3.0), p(5.0, 3.0)],
            [p(2.0, 0.0), p(nan, 0.0)],
            [p(2.0, 0.0), p(f64::INFINITY, 0.0)],
        ] {
            assert_eq!(stretches_left(side, &[off], 1e-6), [side], "{off:?}");
        }
        let near = [p(2.0, 9e-7), p(5.0, -9e-7)];
        let left = [[side[0], p(2.0, 0.0)], [p(5.0, 0.0), side[1]]];
        assert_eq!(stretches_left(side, &[near], 1e-6), left);
    }

    /// What is shorter than the tolerance is no stretch, at an end or between two pieces, and no
    /// piece taken; exactly the tolerance is one.
    #[test]
    fn what_is_shorter_than_the_tolerance_is_nothing() {
        let left = |taken: &[[f64; 2]]| left_at(8.0, taken, 0.5, as_given());
        // stretches
        assert_eq!(left(&[[0.25, 2.0]]), [[2.0, 8.0]]);
        assert_eq!(left(&[[0.5, 2.0]]), [[0.0, 0.5], [2.0, 8.0]]);
        assert_eq!(left(&[[1.0, 2.0], [2.25, 4.0]]), [[0.0, 1.0], [4.0, 8.0]]);
        assert_eq!(left(&[[2.0, 7.75]]), [[0.0, 2.0]]);
        // pieces, one alone and four that make a longer one
        assert_eq!(left(&[[2.0, 2.25]]), [[0.0, 8.0]]);
        assert_eq!(left(&[[2.0, 2.0]]), [[0.0, 8.0]]);
        let chain = [[2.75, 3.0], [2.0, 2.25], [2.5, 2.75], [2.25, 2.5]];
        assert_eq!(left(&chain), [[0.0, 2.0], [3.0, 8.0]]);
        // a side
        assert!(left_at(0.25, &[], 0.5, as_given()).is_empty());
        assert!(left_at(0.0, &[], 0.0, as_given()).is_empty());
    }

    /// One piece within another, in any order, and pieces that end where the next begins.
    #[test]
    fn specks_closer_than_the_tolerance_take_a_piece_together() {
        let point = |at: f64| [at, at];
        for tol in [1.0, 1e-5] {
            let specks = [1.0, 1.75, 2.5].map(|at| point(at * tol));
            let whole = left_at(5.0 * tol, &specks[..2], tol, as_given());
            assert_eq!(whole.len(), 1, "two of them are shorter than the tolerance");
            assert_eq!(left_at(5.0 * tol, &specks, tol, as_given()).len(), 2);
        }
    }

    #[test]
    fn pieces_that_meet_are_one() {
        let taken = [[2.0, 7.0], [3.0, 4.0], [7.0, 8.0], [9.0, 8.0]];
        let mut order = taken;
        for _ in 0..taken.len() {
            order.rotate_left(1);
            assert_eq!(
                left_at(10.0, &order, 0.0, as_given()),
                [[0.0, 2.0], [9.0, 10.0]]
            );
        }
    }

    #[test]
    fn no_tolerance_leaves_the_side_whole() {
        for tol in [-1.0, f64::NAN] {
            assert_eq!(left_at(10.0, &[[2.0, 3.0]], tol, as_given()), [[0.0, 10.0]]);
        }
    }
}
