// Written for solidcorex. Apache-2.0.
//! Points binned in cubes, to find those within a reach of a place without looking at each.

use std::collections::BTreeMap;

use scx_num::vector3d::Point3;

/// Points binned in cubes of side twice a reach, by index.
#[derive(Debug, Clone)]
pub struct PointGrid {
    side: f64,
    /// `None`: one cube holds every point.
    cells: Option<BTreeMap<[i64; 3], Vec<usize>>>,
    all: Vec<usize>,
}

/// Past this many sides a coordinate's quotient is no longer an exact integer's neighbour.
const EXACT: f64 = 4_503_599_627_370_496.0;

impl PointGrid {
    /// Bins `points` for searches within `reach`. A reach of zero, or a point too many cubes from
    /// the origin to tell neighbours apart, leaves them all in one cube.
    #[must_use]
    pub fn new(points: impl Iterator<Item = Point3>, reach: f64) -> Self {
        let side = 2.0 * reach;
        let points: Vec<Point3> = points.collect();
        let all: Vec<usize> = (0..points.len()).collect();
        let mut cells: BTreeMap<[i64; 3], Vec<usize>> = BTreeMap::new();
        for (i, &p) in points.iter().enumerate() {
            let Some(key) = cell(p, side) else {
                return Self {
                    side,
                    cells: None,
                    all,
                };
            };
            cells.entry(key).or_default().push(i);
        }
        Self {
            side,
            cells: Some(cells),
            all,
        }
    }

    /// The indices in the cube of `p` and its 26 neighbours: every point within the
    /// reach, and others near it. Cube by cube, each in the points' order.
    pub fn near(&self, p: Point3) -> impl Iterator<Item = usize> + '_ {
        let (keys, all): (Vec<[i64; 3]>, &[usize]) = match (&self.cells, cell(p, self.side)) {
            (Some(_), Some([x, y, z])) => {
                let mut keys = Vec::with_capacity(27);
                for dx in -1..=1 {
                    for dy in -1..=1 {
                        for dz in -1..=1 {
                            keys.push([x + dx, y + dy, z + dz]);
                        }
                    }
                }
                (keys, &[])
            }
            _ => (Vec::new(), &self.all),
        };
        let cells = self.cells.as_ref();
        all.iter().copied().chain(
            keys.into_iter()
                .filter_map(move |k| cells.and_then(|c| c.get(&k)))
                .flatten()
                .copied(),
        )
    }
}

/// The cube of `p`; `None` past [`EXACT`] sides or for a zero side.
fn cell(p: Point3, side: f64) -> Option<[i64; 3]> {
    if side <= 0.0 || !side.is_finite() {
        return None;
    }
    let k = |c: f64| {
        let q = (c / side).floor();
        #[expect(
            clippy::cast_possible_truncation,
            reason = "within 2^52, checked just before"
        )]
        (q.is_finite() && q.abs() < EXACT).then_some(q as i64)
    };
    Some([k(p.x)?, k(p.y)?, k(p.z)?])
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every point within the reach is among those named, wherever the cubes' sides fall, and
    /// far ones are not.
    #[test]
    fn near_names_every_point_within_the_reach() {
        let line: Vec<Point3> = (-50..50)
            .map(|i| Point3::new(f64::from(i) * 0.37, f64::from(i % 7) * 0.2, 0.0))
            .collect();
        let grid = PointGrid::new(line.iter().copied(), 0.5);
        for &p in &line {
            let near: Vec<usize> = grid.near(p).collect();
            assert!(near.len() < 20, "{}", near.len());
            for (i, q) in line.iter().enumerate() {
                assert!(p.distance(*q) > 0.5 || near.contains(&i), "{p:?} {q:?}");
            }
        }
    }

    /// With no reach, or a point past the exact cubes, one cube holds all.
    #[test]
    fn one_cube_holds_all_where_cubes_cannot_tell() {
        let near = |points: [Point3; 2], reach: f64| {
            let grid = PointGrid::new(points.into_iter(), reach);
            grid.near(Point3::new(9.0, 9.0, 9.0)).collect::<Vec<_>>()
        };
        let (a, far) = (Point3::new(0.0, 0.0, 0.0), Point3::new(1e30, 0.0, 0.0));
        assert_eq!(near([a, a], 0.0), [0, 1]);
        assert_eq!(near([a, far], 1.0), [0, 1]);
        assert!(near([a, a], 1.0).is_empty());
    }
}
