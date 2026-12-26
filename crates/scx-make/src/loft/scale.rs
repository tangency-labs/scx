// Written for solidcorex. Apache-2.0.
//! A loft whose slices are all copies of one shape, and whether they shrink through their centre
//! (PF7644).
//!
//! Where every slice of a skin across its sections is `P(v) + s(v) E`, one shape `E` moved by `P`
//! and scaled by the one number `s`, that number says all there is to say of a neck: circles on
//! any centres, and copies of one profile set down alike. `s` keeps its sign. A radius, an area or
//! a box does not: a circle of radius `-r` goes round `pi r^2` too, the same way.
//!
//! - **Read and decided** by [`NurbsSurface::slice_scale`]: `s` has a proved sign at each place, or
//!   none.
//! - **Crossed.** Between two sections the sign changes and changes back, or between two of one
//!   sign at all: the wall runs through its centre, and comes back through it, which no section
//!   asks for.
//! - **One point.** The sign changes once between two sections turned half round to each other, or
//!   between a section and the point the loft ends in next to it, which asks for neither sign. Two
//!   solids share a point there, and each is a loft of its own that ends in it. Opposite signs on
//!   either side of a stretch that has none prove an odd number of zeros in it, not one: it is one
//!   where the numerator is proved to rise, or to fall, all along the stretch, and with it every
//!   numerator whose coefficients are within the margin of its own. So is the zero at the point a
//!   loft ends in the only one near it where the numerator runs to it all along the stretch
//!   beside it.
//! - **Unsure.** The sign is the same on both sides of a place where none is proved, or it changes
//!   there and is not proved to change once. The slice is within the margin of a point there, or
//!   the halving did not tell. Two solids that touch, a neck too narrow to tell and a crossing as
//!   small all look so, and nothing is claimed of it: a touch is a double zero, which no skin
//!   rounded to doubles is proved to have.
//!
//! A neck wider than the margin, however narrow, is open, and one that goes past 0 by more is
//! crossed.

use scx_nurbs_surface::{NurbsSurface, ScaleCell};

/// What the scale of a skin's slices does between its sections.
#[derive(Debug, Clone, PartialEq)]
pub(super) enum Scale {
    /// It is proved clear of 0 all along.
    Open,
    /// It goes through 0 where the sections do not ask for it, first about here.
    Crosses(f64),
    /// It is proved to be 0 once about each of these places, in order, and nowhere else.
    Points {
        at: Vec<f64>,
        /// Whether the slices are copies of one shape to the rounding of a skin's solve. Where
        /// not, the scale is a mean's: the shape's own widths may be 0 one after another there,
        /// within what the slices differ by.
        exact: bool,
    },
    /// It is not proved clear of 0 here, nor to go through it.
    Unsure(f64),
}

/// What the scale of the slices of `skin` does between its sections at `stations`, in order;
/// `None` where its slices are not proved copies of one shape to an eighth of `zone`.
///
/// `points`: whether the first station and the last are points the loft ends in, where the scale
/// is 0.
// perf: every control point read twice in interval arithmetic; the halving only where the rows'
// own scales come near 0 (PF7644).
pub(super) fn scale(
    skin: &NurbsSurface<3>,
    stations: &[f64],
    points: [bool; 2],
    zone: f64,
) -> Option<Scale> {
    let copies = skin.slice_scale()?;
    if copies.off() > 0.125 * zone {
        return None;
    }
    let mut cells = copies.signs()?;
    let mut unsure = None;
    if points[1] && cells.last()?.sign.is_none() {
        // Down to the point it ends in, or through 0 before it as well.
        let end = cells.pop()?;
        if end.rises.is_none() || end.rises == cells.last()?.sign {
            unsure = Some(f64::midpoint(end.from, end.to));
        }
    }
    if points[0] && cells.first()?.sign.is_none() {
        // Up from it, the same.
        let end = cells.remove(0);
        if end.rises.is_none() || end.rises != cells.first()?.sign {
            unsure = Some(f64::midpoint(end.from, end.to));
        }
    }
    // An end that has no sign is a section shrunk to nothing.
    cells.first()?.sign?;
    cells.last()?.sign?;
    let sign_at = |v: f64| {
        let at = cells.iter().find(|c| v <= c.to).or_else(|| cells.last());
        at.and_then(|c| c.sign)
    };
    let mut necks = Vec::new();
    for pair in stations.windows(2) {
        let &[from, to] = pair else { continue };
        let (a, b) = (sign_at(from)?, sign_at(to)?);
        // From a section that has a sign on: where it changes, and where it has none.
        let (mut last, mut last_from, mut open) = (a, from, None::<ScaleCell>);
        let mut changes = Vec::new();
        for c in cells.iter().filter(|c| from < c.to && c.from < to) {
            match c.sign {
                None => open = Some(*c),
                Some(sign) => {
                    if sign != last {
                        changes.push(copies.zero([last_from, c.to], sign)?);
                    }
                    let once = sign != last && open.is_some_and(|o| o.rises == Some(sign));
                    if !once && (sign != last || open.is_some()) {
                        let (from, to) = open.map_or((c.from, c.from), |o| (o.from, o.to));
                        unsure = unsure.or_else(|| Some(f64::midpoint(from, to)));
                    }
                    last_from = c.from;
                    (last, open) = (sign, None);
                }
            }
        }
        let forced = usize::from(a != b);
        if changes.len() > forced {
            return changes.first().map(|&v| Scale::Crosses(v));
        }
        necks.append(&mut changes);
    }
    necks.sort_by(f64::total_cmp);
    Some(match unsure {
        Some(v) => Scale::Unsure(v),
        None if necks.is_empty() => Scale::Open,
        None => Scale::Points {
            at: necks,
            exact: copies.exact(),
        },
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use scx_num::fmath;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;

    const ZONE: f64 = 1.0e-5;
    /// 2^-46.
    const TINY: f64 = 1.0 / (1_u64 << 46) as f64;
    /// Between two places of any even sampling: no small fraction.
    const A: f64 = 0.387_298_334_620_741_7;

    /// A skin of a five point ring, open or closed alike, turned by `angle`, whose scale is
    /// `(t - A)^2 + e`, with a knot at each of `knots`; its middle goes along a slanted line, and
    /// each control point is moved by up to `noise`.
    fn skin(e: f64, angle: f64, knots: &[f64], noise: f64) -> NurbsSurface<3> {
        let ring = [
            [3.0, 1.0],
            [-2.0, 2.0],
            [-1.0, -2.0],
            [2.0, -1.0],
            [3.0, 1.0],
        ];
        let across: Vec<f64> = [&[0.0; 3][..], knots, &[1.0; 3]].concat();
        let rows: Vec<[f64; 2]> = across
            .get(1..across.len() - 1)
            .unwrap()
            .windows(2)
            .map(|w| [w[0], w[1]])
            .collect();
        let (sin, cos) = fmath::sin_cos(angle);
        let mut points = Vec::new();
        for (i, [x, y]) in ring.into_iter().enumerate() {
            let (x, y) = (x * cos - y * sin, x * sin + y * cos);
            for (j, &[p, q]) in rows.iter().enumerate() {
                // The blossoms of the scale and of the parameter.
                let s = p * q - A * (p + q) + A * A + e;
                let t = 0.5 * (p + q);
                let off = noise * if (i + j).is_multiple_of(2) { 1.0 } else { -1.0 };
                points.push([
                    20.0 * s * x + 7.0 * t + off,
                    20.0 * s * y - 3.0 * t,
                    30.0 * t,
                ]);
            }
        }
        NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
            KnotVector::new(2, across).unwrap(),
            Net::new(ring.len(), rows.len(), points).unwrap(),
            None,
        )
        .unwrap()
    }

    /// A scale that touches 0, and one that misses it or goes past it by less than a skin's
    /// rounding: nothing tells them apart, and none is claimed. A little more and it is open or
    /// crossed. Its zeros are between samples or at a knot, turned and split.
    #[test]
    fn a_touch_is_neither_a_neck_nor_a_crossing() {
        for angle in [0.0, 0.3] {
            for knots in [&[][..], &[0.5], &[A], &[A, A], &[0.2, A, 0.7]] {
                let of = |e: f64| {
                    scale(&skin(e, angle, knots, 0.0), &[0.0, 1.0], [false; 2], ZONE).unwrap()
                };
                for e in [0.0, TINY, -TINY] {
                    let Scale::Unsure(at) = of(e) else {
                        panic!("{angle} {knots:?} {e} {:?}", of(e));
                    };
                    assert!((at - A).abs() < 1.0e-5, "{at}");
                }
                for e in [1.0e-9, 1.0e-6, 1.0e-3] {
                    assert_eq!(of(e), Scale::Open, "{angle} {knots:?} {e}");
                    let Scale::Crosses(at) = of(-e) else {
                        panic!("{angle} {knots:?} {e} {:?}", of(-e));
                    };
                    assert!((at - (A - e.sqrt())).abs() < 1.0e-6, "{e} {at}");
                }
            }
        }
    }

    /// A square whose row `j` is `rows[j].0` times as wide, all of its weights `rows[j].1`.
    fn squares(rows: &[(f64, f64)], across: &[f64], degree: usize) -> NurbsSurface<3> {
        let ring = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
        let last = (rows.len() - 1) as f64;
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for [x, y] in ring {
            for (j, &(s, w)) in rows.iter().enumerate() {
                points.push([s * x, s * y, j as f64 / last]);
                weights.push(w);
            }
        }
        NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
            KnotVector::new(degree, across.to_vec()).unwrap(),
            Net::new(ring.len(), rows.len(), points).unwrap(),
            Some(Net::new(ring.len(), rows.len(), weights).unwrap()),
        )
        .unwrap()
    }

    /// A prism whose weights fall to 2^-48 between its ends is as wide there as anywhere: the scale
    /// is its numerator over its denominator at the same place. So is a neck of a tenth that has
    /// them open, and one of a tenth turned round crossed.
    #[test]
    fn weights_that_fall_away_are_no_neck() {
        let small = 0.25 * TINY;
        let across = [0.0, 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 1.0];
        let of = |s: f64| {
            let rows = [(1.0, 1.0), (s, small), (s, small), (1.0, 1.0)];
            scale(&squares(&rows, &across, 1), &[0.0, 1.0], [false; 2], ZONE)
        };
        assert_eq!(of(1.0), Some(Scale::Open));
        assert_eq!(of(0.1), Some(Scale::Open));
        assert!(
            matches!(of(-0.1), Some(Scale::Crosses(_))),
            "{:?}",
            of(-0.1)
        );
    }

    /// `(v - 1/2)^2 + e`, by rows that are its Bernstein coefficients exactly: 2^-46 above 0 it is
    /// open, 2^-46 below it has two zeros, and at 0 it touches. All three are within a skin's
    /// rounding of each other, so of none is a touch claimed.
    #[test]
    fn a_neck_of_two_to_the_minus_46_is_no_touch() {
        for e in [0.0, TINY, -TINY] {
            let rows = [(0.25 + e, 1.0), (-0.25 + e, 1.0), (0.25 + e, 1.0)];
            let skin = squares(&rows, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2);
            let got = scale(&skin, &[0.0, 1.0], [false; 2], ZONE);
            assert!(
                matches!(got, Some(Scale::Unsure(at)) if (at - 0.5).abs() < 1.0e-5),
                "{e} {got:?}"
            );
        }
    }

    /// `x^3 - 3 h x` with `x = 1 - 2 v` and `h = 2^-32` changes sign between its ends and has three
    /// zeros, 1.5e-5 apart, with less than a skin's rounding between them: not one point. `x`
    /// itself, in the same coefficients, is 0 once.
    #[test]
    fn three_zeros_close_together_are_not_one() {
        let h = 1.0 / (1_u64 << 32) as f64;
        let across = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let of = |rows: [f64; 4]| {
            let rows = rows.map(|s| (s, 1.0));
            scale(&squares(&rows, &across, 3), &[0.0, 1.0], [false; 2], ZONE)
        };
        let got = of([1.0 - 3.0 * h, -1.0 - h, 1.0 + h, -1.0 + 3.0 * h]);
        assert!(
            matches!(got, Some(Scale::Unsure(at)) if (at - 0.5).abs() < 1.0e-4),
            "{got:?}"
        );
        let got = of([1.0, 1.0 / 3.0, -1.0 / 3.0, -1.0]);
        let Some(Scale::Points { at, exact: true }) = got else {
            panic!("{got:?}")
        };
        assert!(at.len() == 1 && (at[0] - 0.5).abs() < 1.0e-12, "{at:?}");
    }

    /// Down to the point a loft ends in: `(1 - v)(1 - c v)` is 0 at `1 / c` too. Well before the
    /// end that is a neck, past the end there is none, and 2^-30 before it the two are not told
    /// apart.
    #[test]
    fn a_zero_beside_the_end_point_is_not_the_end_point() {
        let of = |other: f64| {
            let c = 1.0 / other;
            let rows = [(1.0, 1.0), (0.5 - 0.5 * c, 1.0), (0.0, 1.0)];
            let skin = squares(&rows, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2);
            scale(&skin, &[0.0, 1.0], [false, true], ZONE).unwrap()
        };
        let Scale::Points { at, exact: true } = of(0.8) else {
            panic!("{:?}", of(0.8))
        };
        assert!(at.len() == 1 && (at[0] - 0.8).abs() < 1.0e-12, "{at:?}");
        assert_eq!(of(1.5), Scale::Open);
        let near = of(1.0 - 1.0 / f64::from(1_u32 << 30));
        assert!(matches!(near, Scale::Unsure(at) if at > 0.999), "{near:?}");
        // From the point on, the same.
        let from = |other: f64| {
            let c = 1.0 / other;
            let rows = [(0.0, 1.0), (0.5 - 0.5 * c, 1.0), (1.0, 1.0)];
            let skin = squares(&rows, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2);
            scale(&skin, &[0.0, 1.0], [true, false], ZONE).unwrap()
        };
        let Scale::Points { at, exact: true } = from(0.8) else {
            panic!("{:?}", from(0.8))
        };
        assert!(at.len() == 1 && (at[0] - 0.2).abs() < 1.0e-12, "{at:?}");
        assert_eq!(from(1.5), Scale::Open);
        let near = from(1.0 - 1.0 / f64::from(1_u32 << 30));
        assert!(matches!(near, Scale::Unsure(at) if at < 0.001), "{near:?}");
    }

    /// Slices that are copies to 1e-7 only: a neck wider than that is still open or crossed, and
    /// of a narrower one nothing is said.
    #[test]
    fn a_neck_within_what_the_slices_differ_by_is_undecided() {
        let of = |e: f64| scale(&skin(e, 0.3, &[0.5], 1.0e-7), &[0.0, 1.0], [false; 2], ZONE);
        assert!(matches!(of(0.0), Some(Scale::Unsure(_))), "{:?}", of(0.0));
        assert_eq!(of(1.0e-6), Some(Scale::Open));
        assert!(matches!(of(-1.0e-6), Some(Scale::Crosses(_))));
        let rough = skin(-1.0e-2, 0.0, &[], 1.0e-4);
        assert_eq!(scale(&rough, &[0.0, 1.0], [false; 2], ZONE), None);
    }

    /// The same skin read with a section between the two zeros: that section is turned half round
    /// itself, so each change of sign is its own, and none is a crossing.
    #[test]
    fn sections_turned_half_round_change_its_sign_once() {
        let s = skin(-0.04, 0.0, &[], 0.0);
        let Some(Scale::Points { at, exact: true }) = scale(&s, &[0.0, A, 1.0], [false; 2], ZONE)
        else {
            panic!("no points")
        };
        assert_eq!(at.len(), 2);
        assert!((at[0] - (A - 0.2)).abs() < 1.0e-12, "{at:?}");
        assert!((at[1] - (A + 0.2)).abs() < 1.0e-12, "{at:?}");
        let crossed = scale(&s, &[0.0, 1.0], [false; 2], ZONE);
        assert!(matches!(crossed, Some(Scale::Crosses(_))), "{crossed:?}");
    }
}
