// Written for solidcorex. Apache-2.0.
//! A net closed round the z axis in four quarter arcs with any knots between them, and a sheet over a
//! part of its turn, for tests of what is read of one.

use std::sync::Arc;

use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Budget;
use scx_num::extent2d::Extent2d;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::{GenError, Result};

/// The control points of the circle of radius `r` about the origin as four quarter arcs,
/// counter-clockwise from `quarter` quarters past the y axis, to go with the weights of [`round_net`].
#[must_use]
pub fn quarter_arcs(r: f64, quarter: usize) -> [[f64; 2]; 9] {
    core::array::from_fn(|i| {
        // the corners and the middles of the square round the circle, in eighths of a turn
        let [x, y] = match (i + 2 * quarter) % 8 {
            0 => [0.0, 1.0],
            1 => [-1.0, 1.0],
            2 => [-1.0, 0.0],
            3 => [-1.0, -1.0],
            4 => [0.0, -1.0],
            5 => [1.0, -1.0],
            6 => [1.0, 0.0],
            _ => [1.0, 1.0],
        };
        [r * x, r * y]
    })
}

/// The net whose quarter arcs run along `axis` between the knots `corners`, with a period there, and
/// across them from 0 to 1 by one Bezier span on `rows`, each the control points of one way round
/// ([`quarter_arcs`], with a height).
///
/// # Errors
///
/// Knots that do not go up, fewer than two rows, or rows that do not close.
pub fn round_net(
    axis: ParamAxis,
    corners: [f64; 5],
    rows: &[[[f64; 3]; 9]],
) -> Result<NurbsSurface<3>> {
    fn part<T, E>(made: core::result::Result<T, E>) -> Result<T> {
        made.map_err(|_| GenError::Degenerate("round net"))
    }
    let n = rows.len();
    let [a, b, c, d, e] = corners;
    let round = part(KnotVector::new(2, vec![a, a, a, b, b, c, c, d, d, e, e, e]))?;
    let ends = [vec![0.0; n], vec![1.0; n]].concat();
    let across = part(KnotVector::new(n.saturating_sub(1), ends))?;
    // the net's cells row by row, each as its place across and round
    let (size, cells, u, v): (_, Vec<(usize, usize)>, _, _) = match axis {
        ParamAxis::U => {
            let cells = (0..9).flat_map(|i| (0..n).map(move |j| (j, i)));
            ((9, n), cells.collect(), round, across)
        }
        ParamAxis::V => {
            let cells = (0..n).flat_map(|j| (0..9).map(move |i| (j, i)));
            ((n, 9), cells.collect(), across, round)
        }
    };
    let point = |&(j, i): &(usize, usize)| rows.get(j)?.get(i).copied();
    let points = cells.iter().filter_map(point).collect();
    let weight = |&(_, i): &(usize, usize)| if i % 2 == 1 { 0.5_f64.sqrt() } else { 1.0 };
    let points = part(Net::new(size.0, size.1, points))?;
    let weights = part(Net::new(size.0, size.1, cells.iter().map(weight).collect()))?;
    part(part(NurbsSurface::new(u, v, points, Some(weights)))?.with_period(axis))
}

/// The sheet of one face on `net`, closed along `axis`, from `lo` to `hi` along it and over the whole of
/// the other direction, its front on the side of the net's normal; and its face. Over the whole turn it
/// has a seam.
///
/// # Errors
///
/// A range that is empty or past the net's knots, or a part the draft refuses.
pub fn round_sheet(
    net: &NurbsSurface<3>,
    axis: ParamAxis,
    [lo, hi]: [f64; 2],
    doc: &Document,
) -> Result<(Brep, FaceId)> {
    let d = net.domain();
    let over = match axis {
        ParamAxis::U => Extent2d::from_bounds(lo, d.y_min(), hi, d.y_max()),
        ParamAxis::V => Extent2d::from_bounds(d.x_min(), lo, d.x_max(), hi),
    };
    let over = over.ok_or(GenError::Degenerate("round sheet"))?;
    let bad = |_| GenError::Degenerate("round sheet");
    let loops = box_loops(&over).map_err(bad)?;
    let on = Surface::Nurbs(Arc::new(net.clone()));
    // all its edges run along a parameter, which asks nothing of the budget
    let (held, mut none) = (net.clone().opened([true; 2]), Budget::new(0));
    iso_sheet(&on, &held, loops, over == d, &mut none, *doc).map_err(bad)
}

/// Knots `-2^40, -2^39, -2^-14, 0, 2^-14` for [`round_net`]: the first and the period, rounded, come
/// to 0, a quarter of the turn before the last. The last two quarters are as wide as each other.
pub const ROUNDED_SHORT: [f64; 5] = [
    -1_099_511_627_776.0,
    -549_755_813_888.0,
    -6.103_515_625e-5,
    0.0,
    6.103_515_625e-5,
];

/// [`ROUNDED_SHORT`] the other way round, `-2^-14, 0, 2^-14, 2^39, 2^40`: here the last knot less the
/// period, rounded, comes to 0, a quarter of the turn after the first. The first and the period come
/// to the last knot.
pub const ROUNDED_LATE: [f64; 5] = [
    -6.103_515_625e-5,
    0.0,
    6.103_515_625e-5,
    549_755_813_888.0,
    1_099_511_627_776.0,
];

#[cfg(test)]
mod tests {
    use core::f64::consts::FRAC_PI_2;

    use scx_num::fmath::{cos, powi, sin};
    use scx_nurbs::Approach;

    use super::*;

    /// The wall closes, and stands on its cylinder at the corners and the middle of each quarter,
    /// whichever way its net runs and wherever it starts.
    #[test]
    fn a_round_net_is_on_its_cylinder() {
        for (axis, corners) in [
            (ParamAxis::U, [0.0, 0.25, 0.5, 0.75, 1.0]),
            (ParamAxis::V, [0.0, 0.25, 0.5, 0.75, 1.0]),
            (ParamAxis::U, ROUNDED_SHORT),
            (ParamAxis::V, ROUNDED_SHORT),
            (ParamAxis::U, ROUNDED_LATE),
            (ParamAxis::V, ROUNDED_LATE),
        ] {
            for quarter in 0..4 {
                let rows = [0.0, 3.0].map(|z| quarter_arcs(2.0, quarter).map(|[x, y]| [x, y, z]));
                let net = round_net(axis, corners, &rows).unwrap();
                assert_eq!(net.period(axis), Some(corners[4] - corners[0]));
                for (k, w) in corners.windows(2).enumerate() {
                    for half in [0.0, 0.5] {
                        let t = w[0] + half * (w[1] - w[0]);
                        let uv = match axis {
                            ParamAxis::U => [t, 0.5],
                            ParamAxis::V => [0.5, t],
                        };
                        let p = net.point(uv, [Approach::Above; 2]).unwrap();
                        let a = FRAC_PI_2 * ((k + quarter) as f64 + half + 1.0);
                        for (x, y) in p.iter().zip([2.0 * cos(a), 2.0 * sin(a), 1.5]) {
                            assert!(
                                (x - y).abs() < 1e-12,
                                "{axis:?} {corners:?} {quarter}: {p:?}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn the_period_of_the_short_knots_rounds_to_an_end_before_the_last() {
        let [first, _, _, before, last] = ROUNDED_SHORT;
        assert_eq!((first + (last - first), before), (0.0, 0.0));
        assert_eq!(last, powi(2.0, -14));
        assert_eq!(first, -powi(2.0, 40));
        // the last less the period is the first here, so only the one end is rounded
        assert_eq!(last - (last - first), first);
    }

    #[test]
    fn the_period_of_the_late_knots_rounds_to_a_start_after_the_first() {
        assert_eq!(
            ROUNDED_LATE,
            core::array::from_fn(|i| 0.0 - ROUNDED_SHORT[4 - i])
        );
        let [first, after, _, _, last] = ROUNDED_LATE;
        assert_eq!((last - (last - first), after), (0.0, 0.0));
        assert_eq!(first + (last - first), last);
    }
}
