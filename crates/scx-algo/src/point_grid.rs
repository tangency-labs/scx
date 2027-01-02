// Written for solidcorex. Apache-2.0.
//! Points binned in cubes, to find those within a reach of a place without looking at each.

use std::collections::HashMap;

use scx_base::hash::FixedState;
use scx_base::union_find;
use scx_num::vector3d::Point3;

// perf: a tuple is hashed as its three words, an array with its length and byte count too.
/// A cube, by its place along each axis.
type Cube = (i64, i64, i64);

/// Points binned in cubes of side twice a reach, by index.
#[derive(Debug, Clone)]
pub struct PointGrid {
    side: f64,
    /// `None`: one cube holds every point.
    cells: Option<HashMap<Cube, Vec<usize>, FixedState>>,
    /// How many points there are.
    len: usize,
}

/// Past this many sides a coordinate's quotient is no longer an exact integer's neighbour.
const EXACT: f64 = 4_503_599_627_370_496.0;

impl PointGrid {
    /// Bins `points` for searches within `reach`. A reach of zero, or a point too many cubes from
    /// the origin to tell neighbours apart, leaves them all in one cube.
    #[must_use]
    pub fn new(points: impl Iterator<Item = Point3>, reach: f64) -> Self {
        let side = 2.0 * reach;
        let mut cells = Some(HashMap::<_, Vec<usize>, _>::with_hasher(FixedState));
        let mut len = 0;
        for (i, p) in points.enumerate() {
            len = i + 1;
            match (cells.as_mut(), cell(p, side)) {
                (Some(cells), Some(key)) => cells.entry(key).or_default().push(i),
                _ => cells = None,
            }
        }
        Self { side, cells, len }
    }

    /// The indices in the cube of `p` and its 26 neighbours: every point within the
    /// reach, and others near it. Cube by cube, each in the points' order.
    pub fn near(&self, p: Point3) -> impl Iterator<Item = usize> + '_ {
        let cubes = self.cells.as_ref().zip(cell(p, self.side));
        let all = if cubes.is_some() { 0 } else { self.len };
        (0..all).chain(
            cubes
                .into_iter()
                .flat_map(|(cells, (x, y, z))| {
                    (0..27).filter_map(move |k| {
                        cells.get(&(x + k / 9 - 1, y + k / 3 % 3 - 1, z + k % 3 - 1))
                    })
                })
                .flatten()
                .copied(),
        )
    }
}

/// The cube of `p`; `None` past [`EXACT`] sides or for a zero side.
fn cell(p: Point3, side: f64) -> Option<Cube> {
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
    Some((k(p.x)?, k(p.y)?, k(p.z)?))
}

/// Which points lie close together: for each point the index of the first point of its group.
/// Two points no more than `reach` apart are of one group, and so are points that a chain of such
/// pairs links, so a group can be far longer than `reach`. A point that is not finite is alone.
/// The groups do not depend on the points' order; the index named is the group's lowest.
///
/// Each point is measured against those before it in its own cube of a [`PointGrid`] and the
/// cubes round it: a step for each. Points spread out cost a few steps each, `n` of them within
/// one reach `n (n - 1) / 2`.
///
/// # Errors
///
/// What `go_on` fails with. It is asked before each point is read and before each step, so a
/// caller that counts its calls bounds the work and can stop it.
pub fn groups_within<E>(
    points: &[Point3],
    reach: f64,
    mut go_on: impl FnMut() -> Result<(), E>,
) -> Result<Vec<usize>, E> {
    let mut finite = Vec::new();
    let mut size = 0.0_f64;
    for (i, p) in points.iter().enumerate() {
        go_on()?;
        if p.is_finite() {
            finite.push((i, *p));
            size = size.max(p.max_dimension());
        }
    }
    // Cubes no finer than an index can count: with no reach, equal points still share one.
    let side = reach.max(size * 1e-12).max(f64::MIN_POSITIVE);
    let grid = PointGrid::new(finite.iter().map(|f| f.1), side);
    let mut parent: Vec<usize> = (0..points.len()).collect();
    for (k, &(i, p)) in finite.iter().enumerate() {
        for other in grid.near(p) {
            go_on()?;
            if let Some(&(j, q)) = finite.get(other).filter(|_| other < k)
                && p.distance(q) <= reach
            {
                union_find::join(&mut parent, j, i);
            }
        }
    }
    Ok((0..points.len())
        .map(|i| union_find::root(&mut parent, i))
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn groups(points: &[Point3], reach: f64) -> Vec<usize> {
        groups_within(points, reach, || Ok::<(), ()>(())).unwrap()
    }

    /// Points 1 apart in a row are one group at a reach of exactly 1 and apart just under it; the
    /// pair far off and the point that is no number stay out of it.
    #[test]
    fn a_chain_of_near_points_is_one_group() {
        let at = |x: f64| Point3::new(x, 0.0, 0.0);
        let points = [
            at(3.0),
            at(1.0),
            at(40.0),
            at(f64::NAN),
            at(2.0),
            at(0.0),
            at(40.5),
        ];
        assert_eq!(groups(&points, 1.0), [0, 0, 2, 3, 0, 0, 2]);
        assert_eq!(groups(&points, 0.999), [0, 1, 2, 3, 4, 5, 2]);
        assert_eq!(groups(&points, 0.0), [0, 1, 2, 3, 4, 5, 6]);
        assert!(groups(&[], 1.0).is_empty());
    }

    /// The groups are those of measuring every pair, in any order of the points, beside a point
    /// very far out too.
    #[test]
    fn groups_are_those_of_every_pair() {
        let mut points: Vec<Point3> = (0..120_u32)
            .map(|i| {
                let c = |k: u32| f64::from((i * k + i * i) % 101) * 0.1 - 5.0;
                Point3::new(c(37), c(53), c(71))
            })
            .collect();
        points.extend([points[3], Point3::new(1e30, 0.0, 0.0), points[3]]);
        for _ in 0..2 {
            for reach in [0.0, 0.5, 1.2, 2.5] {
                let mut slow: Vec<usize> = (0..points.len()).collect();
                for i in 0..points.len() {
                    for j in 0..i {
                        if points[i].distance(points[j]) <= reach {
                            union_find::join(&mut slow, j, i);
                        }
                    }
                }
                let slow: Vec<usize> = (0..points.len())
                    .map(|i| union_find::root(&mut slow, i))
                    .collect();
                assert_eq!(groups(&points, reach), slow, "{reach}");
            }
            points.reverse();
        }
    }

    /// The work is asked for before it is done: the exact grant is enough, one short or none
    /// fails, and four times the points, as far apart, cost about four times as much.
    #[test]
    fn work_is_asked_for_first_and_grows_with_the_points() {
        let row = |n: u32| -> Vec<Point3> {
            (0..n)
                .map(|i| Point3::new(f64::from(i), 0.0, 0.0))
                .collect()
        };
        let run = |points: &[Point3], grant: u64| {
            let mut used = 0;
            let out = groups_within(points, 0.5, || {
                if used == grant {
                    return Err(());
                }
                used += 1;
                Ok(())
            });
            (out, used)
        };
        let short = run(&row(100), u64::MAX).1;
        let long = run(&row(400), u64::MAX).1;
        assert!(long <= 4 * short + 16, "{short} {long}");
        assert!(run(&row(100), short).0.is_ok());
        assert_eq!(run(&row(100), short - 1).0, Err(()));
        assert_eq!(run(&row(100), 0), (Err(()), 0));
    }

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

    /// Points exactly the reach apart, and a rounding less, on every side of a cube's corner, at
    /// the origin and as far off as the cubes go: each is named, once, and cube by cube in the
    /// points' order.
    #[test]
    fn a_point_exactly_at_the_reach_is_named_far_off_too() {
        for (reach, off) in [(0.5, 0.0), (1e-5, 1e3), (1e-5, 1e9), (0.3, -1e14)] {
            for i in 0..27_i32 {
                let way = [i / 9 - 1, i / 3 % 3 - 1, i % 3 - 1].map(f64::from);
                for from in [0.0, reach, 0.999 * reach] {
                    let p = Point3::new(off + from, off - from, from);
                    let q = p + reach * scx_num::vector3d::Vec3::new(way[0], way[1], way[2]);
                    let far = p + scx_num::vector3d::Vec3::new(1e3 * reach, 0.0, 0.0);
                    let points = [q, far, p, q];
                    let grid = PointGrid::new(points.into_iter(), reach);
                    let near: Vec<usize> = grid.near(p).collect();
                    let once = |i| near.iter().filter(|&&n| n == i).count() == 1;
                    assert!([0, 2, 3].into_iter().all(once), "{p:?} {q:?} {near:?}");
                    let keys = |i: &usize| (points.get(*i).map(|&p| cell(p, 2.0 * reach)), *i);
                    assert!(near.is_sorted_by_key(keys), "{near:?}");
                }
            }
        }
    }
}
