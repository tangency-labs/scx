// Written for solidcorex.
//! The control points a B-spline's knots use, where an end knot is written once too often.
//!
//! ISO 10303-42 gives an end knot at most the multiplicity degree + 1. Some writers give it one
//! more, with one more control point to match. With the knots `t`, control point `i` of degree
//! `p` acts on `t[i]` to `t[i + p + 1]`: at an end knot written `p + 2` times that is no length at
//! all for the outermost point, so it (and its weight) changes nothing and the curve is the one
//! without it. One more still would be two such points, which no writer is known to mean: refused.

use std::ops::Range;

/// Whether knot `i` of `count` distinct knots may have the multiplicity `m` in a spline of
/// `degree`: from 1 to the degree + 1, one more at either end.
pub(super) fn may_repeat(m: usize, i: usize, count: usize, degree: usize) -> bool {
    let end = i == 0 || i + 1 == count;
    m >= 1 && m <= degree + 1 + usize::from(end)
}

/// The range of the `points` control points the knots use, the multiplicities `m` (each one
/// [`may_repeat`] allows, together `points` + `degree` + 1) lowered to degree + 1 at an end
/// where they were one more.
pub(super) fn in_use(m: &mut [usize], points: usize, degree: usize) -> Range<usize> {
    let full = degree + 1;
    let lower = |end: Option<&mut usize>| match end {
        Some(m) if *m > full => {
            *m = full;
            1
        }
        _ => 0,
    };
    let first = lower(m.first_mut());
    let last = lower(m.last_mut());
    first..points.saturating_sub(last)
}

/// The items of `list` in `range`.
pub(super) fn kept<T>(list: Vec<T>, range: &Range<usize>) -> Vec<T> {
    if *range == (0..list.len()) {
        return list;
    }
    list.into_iter()
        .skip(range.start)
        .take(range.len())
        .collect()
}

/// A surface's control net (or its weights), rows along u, with the rows in `u` and the columns
/// in `v`.
pub(super) fn kept_net<T>(net: Vec<Vec<T>>, u: &Range<usize>, v: &Range<usize>) -> Vec<Vec<T>> {
    kept(net, u).into_iter().map(|row| kept(row, v)).collect()
}
