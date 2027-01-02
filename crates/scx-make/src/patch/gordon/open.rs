// Written for solidcorex. Apache-2.0.
//! Whether a surface placed again ([`super::again`]) lies open: it bends nowhere sharply back and
//! doesn't run through itself (issue #4531).
//!
//! It is read at the corners of [`CELLS`] by [`CELLS`] equal cells of its parameters, whatever knots
//! it has, and only angles and the order of points are asked. So the answer depends neither on how
//! finely the surface was refitted nor on its size.
//!
//! - **The bend.** The normals of two cells side by side, or corner to corner, are no more than a
//!   right angle apart. A hairpin is wider than a cell, or it is one step of the normal.
//! - **The crossing.** No triangle of a cell crosses one of another cell that it shares no corner
//!   with. Cells that do share one can only meet by a bend as above.
//!
//! Both are readings at points, and no proof: a fold narrower than a cell may pass, and the full check
//! of the body stays what it was. They only hand out less than was made.

use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::super::PatchError;
use super::pace;

/// The cells each way, a power of two.
const CELLS: usize = 256;
/// How many numbers a point of the surface costs to read, about.
const POINT: usize = 32;
/// How many numbers a pair of boxes costs to read, about.
const BOXES: usize = 12;
/// How far inside a triangle a side of another has to pass, as a share of it, to cross it.
const INSIDE: f64 = 1e-9;

/// The corners of the cells, row by row.
struct Cells {
    points: Vec<Point3>,
    /// The boxes of `1, 2, 4, ..` by as many parts of the surface, the cells' own last.
    boxes: Vec<Vec<[[f64; 3]; 2]>>,
}

/// A square part of the surface: its level in [`Cells::boxes`], its row and its column there.
type Part = (usize, usize, usize);

/// The parameters of `s` where it bends sharply back or runs through itself, if it does.
pub(super) fn closes(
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
    if let Some(cell) = bent(&points, budget, stop)? {
        return Ok(Some(uv(cell)));
    }
    let cells = Cells::new(points, budget, stop)?;
    Ok(cells.crossed(budget, stop)?.map(uv))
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

/// The box that holds `a` and `b`.
fn hull(a: [[f64; 3]; 2], b: [[f64; 3]; 2]) -> [[f64; 3]; 2] {
    let each = |[a, b, c]: [f64; 3], [d, e, f]: [f64; 3], of: fn(f64, f64) -> f64| {
        [of(a, d), of(b, e), of(c, f)]
    };
    let ([al, ah], [bl, bh]) = (a, b);
    [each(al, bl, f64::min), each(ah, bh, f64::max)]
}

impl Cells {
    fn new(points: Vec<Point3>, budget: &mut Budget, stop: &Stop) -> Result<Self, PatchError> {
        pace::pay(budget, stop, 2 * points.len() * BOXES)?;
        let empty = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        let mut boxes = vec![
            (0..CELLS * CELLS)
                .map(|k| {
                    let (i, j) = (k / CELLS, k % CELLS);
                    [(i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1)]
                        .map(|(i, j)| corner(&points, i, j).to_array())
                        .into_iter()
                        .fold(empty, |b, p| hull(b, [p, p]))
                })
                .collect::<Vec<_>>(),
        ];
        let mut wide = CELLS;
        while wide > 1 {
            let half = wide / 2;
            let of = |below: &[[[f64; 3]; 2]], i: usize, j: usize| {
                below.get(i * wide + j).copied().unwrap_or(empty)
            };
            let next = boxes.last().map_or_else(Vec::new, |b| {
                (0..half * half)
                    .map(|k| {
                        let (i, j) = (2 * (k / half), 2 * (k % half));
                        [(i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1)]
                            .into_iter()
                            .fold(empty, |h, (i, j)| hull(h, of(b, i, j)))
                    })
                    .collect()
            });
            boxes.push(next);
            wide = half;
        }
        boxes.reverse();
        Ok(Self { points, boxes })
    }

    /// Whether the boxes of two parts are apart.
    fn apart(&self, a: Part, b: Part) -> bool {
        let of = |(level, i, j): Part| self.boxes.get(level)?.get((i << level) + j);
        let (Some([al, ah]), Some([bl, bh])) = (of(a), of(b)) else {
            return true;
        };
        let past = |l: &[f64; 3], h: &[f64; 3]| l.iter().zip(h).any(|(l, h)| l > h);
        past(al, bh) || past(bl, ah)
    }

    /// A cell that crosses another it shares no corner with.
    fn crossed(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<[usize; 2]>, PatchError> {
        let last = self.boxes.len().saturating_sub(1);
        let four = |(level, i, j): Part| {
            [(0, 0), (0, 1), (1, 0), (1, 1)].map(|(a, b)| (level + 1, 2 * i + a, 2 * j + b))
        };
        let mut pairs: Vec<[Part; 2]> = vec![[(0, 0, 0); 2]];
        while let Some([a, b]) = pairs.pop() {
            if a == b {
                if a.0 < last {
                    pace::pay(budget, stop, BOXES)?;
                    let parts = four(a);
                    for (k, &p) in parts.iter().enumerate() {
                        pairs.extend(parts.iter().skip(k).map(|&q| [p, q]));
                    }
                }
                continue;
            }
            if self.apart(a, b) {
                continue;
            }
            pace::pay(budget, stop, 4 * BOXES)?;
            if a.0 < last {
                for p in four(a) {
                    pairs.extend(four(b).map(|q| [p, q]));
                }
                continue;
            }
            let (i, j) = (a.1, a.2);
            if i.abs_diff(b.1).max(j.abs_diff(b.2)) > 1 && self.cells_cross([i, j], [b.1, b.2]) {
                return Ok(Some([i, j]));
            }
        }
        Ok(None)
    }

    /// The two triangles of a cell.
    fn triangles(&self, [i, j]: [usize; 2]) -> [[Point3; 3]; 2] {
        let [a, b, c, d] = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
            .map(|(i, j)| corner(&self.points, i, j));
        [[a, b, c], [a, c, d]]
    }

    fn cells_cross(&self, a: [usize; 2], b: [usize; 2]) -> bool {
        let (a, b) = (self.triangles(a), self.triangles(b));
        a.iter()
            .any(|s| b.iter().any(|t| sides_cross(s, t) || sides_cross(t, s)))
    }
}

/// Whether a side of the triangle `s` passes through the inside of `t`, from one side of it to the
/// other.
fn sides_cross(s: &[Point3; 3], t: &[Point3; 3]) -> bool {
    let [a, b, c] = *t;
    let n = (b - a).cross(c - a);
    let least = INSIDE * n.dot(n);
    let [p, q, r] = *s;
    [(p, q), (q, r), (r, p)].into_iter().any(|(p, q)| {
        let (from, to) = ((p - a).dot(n), (q - a).dot(n));
        if from * to >= 0.0 {
            return false;
        }
        let x = p + (q - p) * (from / (from - to));
        [(a, b), (b, c), (c, a)]
            .into_iter()
            .all(|(e, f)| (f - e).cross(x - e).dot(n) > least)
    })
}

#[cfg(test)]
mod tests {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;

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
        closes(s, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// A wall whose outline makes a loop crosses itself, one that turns round as far and passes itself
    /// by does not, and a wall that comes back beside itself bends sharply where it turns within a
    /// cell. The answer is the same at every size and with knots put in.
    #[test]
    fn a_loop_and_a_hairpin_are_found_at_every_size() {
        let crossing = [[0.0, 0.0], [6.0, 0.0], [10.0, 6.0], [3.0, 8.0], [3.0, -4.0]];
        let passing = [[0.0, 0.0], [6.0, 0.0], [10.0, 6.0], [3.0, 8.0], [3.0, 3.0]];
        let hairpin = [[0.0, 0.0], [10.0, 0.0], [10.0, 0.001], [0.0, 0.001]];
        for (points, closed) in [
            (&crossing[..], true),
            (&passing[..], false),
            (&hairpin[..], true),
        ] {
            for k in [0.01, 1.0, 10.0, 1000.0] {
                let s = wall(points, k);
                assert_eq!(found(&s).is_some(), closed, "{points:?} {k}");
                let mut fine = s;
                for t in [0.11, 0.37, 0.371, 0.52, 0.93] {
                    fine = fine.insert_knot(ParamAxis::U, t, 1).unwrap();
                }
                assert_eq!(found(&fine).is_some(), closed, "{points:?} {k}, more knots");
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
        let got = closes(&s, &mut Budget::new(1000), &Stop::new());
        assert!(matches!(got, Err(PatchError::Exhausted(_))), "{got:?}");
        let stop = Stop::new();
        stop.set();
        let got = closes(&s, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(PatchError::Stopped)), "{got:?}");
    }
}
