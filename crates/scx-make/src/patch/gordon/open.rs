// Written for solidcorex. Apache-2.0.
//! Whether a surface placed again ([`super::again`]) bends nowhere sharply back (issue #4531).
//!
//! It is read at the corners of [`CELLS`] by [`CELLS`] equal cells of its parameters, whatever knots it
//! has: the normals of two cells side by side, or corner to corner, are no more than a right angle apart.
//! A hairpin is wider than a cell, or it is one step of the normal. Only angles are asked, so the answer
//! depends neither on how finely the surface was refitted nor on its size.
//!
//! It is a reading at points and no proof: a fold narrower than a cell may pass, and the full check of the
//! body stays what it was. It only hands out less than was made.

use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::super::PatchError;
use super::pace;

/// The cells each way.
const CELLS: usize = 256;
/// How many numbers a point of the surface costs to read, about.
const POINT: usize = 32;

/// The parameters of `s` where it bends sharply back, if it does.
pub(super) fn bends(
    s: &NurbsSurface<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, PatchError> {
    let at = |axis: ParamAxis, k: usize| {
        let knots = s.knots(axis);
        let (lo, hi) = (knots.first().copied(), knots.last().copied());
        let (lo, hi) = (lo.unwrap_or(0.0), hi.unwrap_or(1.0));
        let t = k as f64 / CELLS as f64;
        lo * (1.0 - t) + hi * t
    };
    let uv = |[i, j]: [usize; 2]| [at(ParamAxis::U, i), at(ParamAxis::V, j)];
    let mut points = Vec::with_capacity((CELLS + 1) * (CELLS + 1));
    for i in 0..=CELLS {
        pace::pay(budget, stop, (CELLS + 1) * POINT)?;
        for j in 0..=CELLS {
            let p = s.point(uv([i, j]), [Approach::Above; 2]);
            points.push(Point3::from_array(p.map_err(PatchError::Surface)?));
        }
    }
    Ok(bent(&points, budget, stop)?.map(uv))
}

/// The corner `[i, j]` of the cells in `points`.
fn corner(points: &[Point3], i: usize, j: usize) -> Point3 {
    points
        .get(i * (CELLS + 1) + j)
        .copied()
        .unwrap_or(Point3::ORIGIN)
}

/// A cell whose normal is more than a right angle from one of its neighbours'. A cell so thin that
/// rounding could make its normal, as beside a side drawn to a point or where a fold runs through its
/// middle, tells nothing: along its row and its column the cells before and after it are neighbours.
fn bent(
    points: &[Point3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[usize; 2]>, PatchError> {
    let size = points
        .iter()
        .flat_map(|p| p.to_array())
        .fold(0.0_f64, |m, c| m.max(c.abs()));
    let noise = gamma(64) * size;
    // of each column the last normal told, and of the row above all of them
    let mut told: Vec<Option<Vec3>> = vec![None; CELLS];
    let mut before: Vec<Option<Vec3>> = Vec::new();
    for i in 0..CELLS {
        pace::pay(budget, stop, 8 * CELLS)?;
        let row: Vec<Option<Vec3>> = (0..CELLS)
            .map(|j| {
                let a = corner(points, i + 1, j + 1) - corner(points, i, j);
                let b = corner(points, i, j + 1) - corner(points, i + 1, j);
                let n = a.cross(b);
                (n.length() > 8.0 * noise * (a.length() + b.length() + noise)).then_some(n)
            })
            .collect();
        let mut left = None;
        for (j, (n, above)) in row.iter().zip(&mut told).enumerate() {
            let Some(n) = *n else { continue };
            let corners = [j.checked_sub(1), Some(j + 1)]
                .map(|k| k.and_then(|k| before.get(k)).copied().flatten());
            let [a, b] = corners;
            if [left, *above, a, b]
                .into_iter()
                .flatten()
                .any(|m| m.dot(n) < 0.0)
            {
                return Ok(Some([i, j]));
            }
            (left, *above) = (Some(n), Some(n));
        }
        before = row;
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::super::{PatchRefusal, Turned};
    use super::*;

    const ZONE: f64 = 1e-5;

    /// The curve through `points` (x, z) of a cubic with knots evenly spread, drawn 10 along y, all of
    /// it `k` times as large.
    fn wall(points: &[[f64; 2]], k: f64) -> NurbsSurface<3> {
        let n = points.len();
        let mut knots = vec![0.0; 4];
        knots.extend((1..n - 3).map(|i| i as f64 / (n - 3) as f64));
        knots.extend([1.0; 4]);
        let net = points
            .iter()
            .flat_map(|[x, z]| [0.0, 10.0].map(|y| [x * k, y * k, z * k]))
            .collect();
        NurbsSurface::new(
            KnotVector::new(3, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(n, 2, net).unwrap(),
            None,
        )
        .unwrap()
    }

    fn found(s: &NurbsSurface<3>) -> Option<[f64; 2]> {
        bends(s, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// A wall that comes back beside itself bends sharply where it turns within a cell, and one that
    /// turns round as far in a wide bend does not. The answer is the same at every size and with knots
    /// put in.
    #[test]
    fn a_hairpin_is_found_at_every_size() {
        let passing = [[0.0, 0.0], [6.0, 0.0], [10.0, 6.0], [3.0, 8.0], [3.0, 3.0]];
        let hairpin = [[0.0, 0.0], [10.0, 0.0], [10.0, 0.001], [0.0, 0.001]];
        for (points, sharp) in [(&passing[..], false), (&hairpin[..], true)] {
            for k in [0.01, 1.0, 10.0, 1000.0] {
                let s = wall(points, k);
                assert_eq!(found(&s).is_some(), sharp, "{points:?} {k}");
                let mut fine = s;
                for t in [0.11, 0.37, 0.371, 0.52, 0.93] {
                    fine = fine.insert_knot(ParamAxis::U, t, 1).unwrap();
                }
                assert_eq!(found(&fine).is_some(), sharp, "{points:?} {k}, more knots");
            }
        }
    }

    /// A place whose surface runs through itself is passed over, with the crossing along lines a quarter
    /// and three quarters of the way, where the search for it has lines of its mesh, or beside them. One
    /// whose loop doesn't reach itself is taken.
    #[test]
    fn a_place_whose_surface_crosses_itself_is_passed_over() {
        let judged = |points: &[[f64; 2]], k: f64, swapped: bool| {
            let s = wall(points, k);
            let s = if swapped { s.swapped() } else { s };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            super::super::runs_on_open(&s, Turned::Refused, ZONE, &mut budget, &stop)
        };
        let looped = [[0.0, 0.0], [6.0, 0.0], [10.0, 6.0], [3.0, 8.0], [3.0, -4.0]];
        let passing = [[0.0, 0.0], [6.0, 0.0], [10.0, 6.0], [3.0, 8.0], [3.0, 3.0]];
        let along = |off: f64| {
            [
                [0.5625, -0.28125],
                [-0.4375, 0.40625 + off],
                [-0.4375, -0.40625],
                [0.5625, 0.28125],
            ]
        };
        let (on, above, below) = (along(0.0), along(1e-4), along(-1e-4));
        for k in [0.01, 1.0, 10.0, 1000.0] {
            for swapped in [false, true] {
                for points in [&looped[..], &on, &above, &below] {
                    let got = judged(points, k, swapped);
                    assert!(
                        matches!(
                            got,
                            Err(PatchError::Refused(
                                PatchRefusal::SurfaceCrossesItself { .. }
                            ))
                        ),
                        "{points:?} {k}: {got:?}"
                    );
                }
                let got = judged(&passing, k, swapped);
                assert!(got.is_ok(), "{k}: {got:?}");
            }
        }
    }

    /// A side drawn to a point is no bend and no crossing: the cells there share it.
    #[test]
    fn a_side_drawn_to_a_point_is_open() {
        let net = vec![
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [5.0, 0.0, 1.0],
            [0.0, 5.0, 1.0],
        ];
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let s = NurbsSurface::new(line(), line(), Net::new(2, 2, net).unwrap(), None).unwrap();
        assert_eq!(found(&s), None);
    }

    /// A fold that runs through the middle of a row of cells leaves them without a normal: those on both
    /// sides of it are told apart still, though the sheet lies flat on itself.
    #[test]
    fn a_fold_through_the_middle_of_cells_is_found() {
        let size = CELLS as f64;
        let turn = (size / 2.0 + 0.5) / size;
        // x = t (2 turn - t), which turns back at `turn`
        let x = [0.0, turn, 2.0 * turn - 1.0];
        let net = x
            .iter()
            .flat_map(|x| [[*x, 0.0, 0.0], [*x, 1.0, 0.0]])
            .collect();
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        for swapped in [false, true] {
            let s = NurbsSurface::new(
                ku.clone(),
                kv.clone(),
                Net::new(3, 2, Vec::clone(&net)).unwrap(),
                None,
            );
            let s = s.unwrap();
            let s = if swapped { s.swapped() } else { s };
            assert!(found(&s).is_some(), "{swapped}");
        }
    }

    /// The look is paid for, and ends with the budget and with the stop.
    #[test]
    fn the_look_is_paid_for_and_stops() {
        let s = wall(&[[0.0, 0.0], [6.0, 0.0], [10.0, 6.0], [3.0, 8.0]], 1.0);
        let got = bends(&s, &mut Budget::new(1000), &Stop::new());
        assert!(matches!(got, Err(PatchError::Exhausted(_))), "{got:?}");
        let stop = Stop::new();
        stop.set();
        let got = bends(&s, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(PatchError::Stopped)), "{got:?}");
    }
}
