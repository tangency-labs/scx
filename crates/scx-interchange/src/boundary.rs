// Written for solidcorex. Apache-2.0.
//! Precision-aware connectivity and boundary checks for source facets (the pin's
//! `faceted_exchange::boundary`). Outcomes do not depend on hash order.

use scx_algo::geom::line::segment_point_distance;
use scx_base::union_find;
use scx_num::vector3d::Point3;

use crate::Map;

fn cell(p: Point3, width: f64) -> [i64; 3] {
    p.to_array().map(|x| (x / width).floor() as i64)
}

/// The cell and its neighbours, leaving out any past the ends of `i64`.
fn around([x, y, z]: [i64; 3]) -> impl Iterator<Item = [i64; 3]> {
    (-1..=1).flat_map(move |dx| {
        (-1..=1).flat_map(move |dy| {
            (-1..=1).filter_map(move |dz| {
                Some([x.checked_add(dx)?, y.checked_add(dy)?, z.checked_add(dz)?])
            })
        })
    })
}

/// The first corner in each transitive group of points at most `tolerance` apart.
/// These representatives describe connectivity; they do not move the source vertices.
#[must_use]
pub fn coincident_vertices(points: &[Point3], tolerance: f64) -> Vec<usize> {
    let mut cells: Map<[i64; 3], Vec<(usize, Point3)>> = Map::default();
    let mut group: Vec<usize> = (0..points.len()).collect();
    for (i, &p) in points.iter().enumerate() {
        let here = cell(p, tolerance);
        for near in around(here) {
            for &(j, q) in cells.get(&near).into_iter().flatten() {
                if p.distance_squared(q) <= tolerance * tolerance {
                    union_find::join(&mut group, i, j);
                }
            }
        }
        cells.entry(here).or_default().push((i, p));
    }
    (0..points.len())
        .map(|i| union_find::root(&mut group, i))
        .collect()
}

#[derive(Clone, Copy)]
struct Edge {
    ring: usize,
    start: usize,
    end: usize,
    a: Point3,
    b: Point3,
}

/// Can each boundary corner be distinguished from every edge not incident on it, at
/// `precision`? A collapsed or invalid boundary is not resolvable. A caller can retain
/// the source facets rather than exporting a polygon whose rings would appear to touch.
pub fn resolvable_rings<'a>(
    points: &[Point3],
    rings: impl IntoIterator<Item = &'a [u32]>,
    precision: f64,
) -> bool {
    if !precision.is_finite() || precision <= 0. {
        return false;
    }
    let mut edges = Vec::new();
    for (ring, ids) in rings.into_iter().enumerate() {
        let mut distinct: Vec<Point3> = Vec::new();
        for &id in ids {
            let Some(&point) = points.get(id as usize) else {
                return false;
            };
            if !point.is_finite() {
                return false;
            }
            if distinct
                .last()
                .is_none_or(|&q| point.distance(q) >= precision)
            {
                distinct.push(point);
            }
        }
        while distinct.len() > 1
            && distinct
                .first()
                .zip(distinct.last())
                .is_some_and(|(&p, &q)| p.distance(q) < precision)
        {
            distinct.pop();
        }
        if distinct.len() < 3 {
            return false;
        }
        let corners = distinct.iter().copied().enumerate();
        edges.extend(
            corners
                .clone()
                .zip(corners.cycle().skip(1))
                .map(|((start, a), (end, b))| Edge {
                    ring,
                    start,
                    end,
                    a,
                    b,
                }),
        );
    }
    if edges.is_empty() {
        return false;
    }
    // Summed in edge order.
    let length: f64 = edges.iter().map(|e| e.a.distance(e.b)).sum();
    let width = (2. * length / edges.len() as f64).max(2. * precision);
    if !width.is_finite() {
        return false;
    }
    let mut cells: Map<[i64; 3], Vec<Edge>> = Map::default();
    for &edge in &edges {
        // The longest edge is at most the sum, so at most the number of edges in steps.
        let steps = ((2. * edge.a.distance(edge.b) / width).ceil() as usize)
            .max(1)
            .min(edges.len());
        let mut previous = None;
        for i in 0..=steps {
            let p = edge.a + (edge.b - edge.a) * (i as f64 / steps as f64);
            let here = cell(p, width);
            if previous.replace(here) != Some(here) {
                cells.entry(here).or_default().push(edge);
            }
        }
    }
    edges.iter().all(|edge| {
        around(cell(edge.a, width)).all(|near| {
            cells.get(&near).into_iter().flatten().all(|other| {
                (other.ring == edge.ring && (other.start == edge.start || other.end == edge.start))
                    || segment_point_distance(other.a, other.b, edge.a).0 >= precision
            })
        })
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn neighbouring_cells_at_integer_limits_do_not_wrap() {
        for edge in [i64::MIN, i64::MAX] {
            let cells: Vec<_> = around([edge; 3]).collect();
            // Two of the three steps on each axis stay in range: 2³.
            assert_eq!(cells.len(), 8);
            assert!(
                cells
                    .iter()
                    .flatten()
                    .all(|&coordinate| coordinate.abs_diff(edge) <= 1)
            );
        }
        assert_eq!(around([0; 3]).count(), 27);
    }

    #[test]
    fn touching_edges_and_transitive_corners_are_not_independent() {
        let points = [
            [0., 0., 0.],
            [4., 0., 0.],
            [0., 4., 0.],
            [0.5, 0.0005, 0.],
            [1., 0.5, 0.],
            [0.5, 1., 0.],
        ]
        .map(Point3::from);
        let rings = [[0, 1, 2], [3, 4, 5]];
        // The inner triangle's corner (0.5, 0.0005) is 0.0005 from the outer's base: apart at
        // 0.0001, touching at 0.001.
        assert!(!resolvable_rings(
            &points,
            rings.iter().map(<[_; 3]>::as_slice),
            0.001
        ));
        assert!(resolvable_rings(
            &points,
            rings.iter().map(<[_; 3]>::as_slice),
            0.0001
        ));
        assert!(!resolvable_rings(&points, [&[0, 4, 7][..]], 0.001));
        // 0 and 2 are 0.8 apart, 2 and 1 are 0.7: one group through 2, though 0 and 1 are 1.5
        // apart.
        assert_eq!(
            coincident_vertices(
                &[[0., 0., 0.], [1.5, 0., 0.], [0.8, 0., 0.], [3., 0., 0.]].map(Point3::from),
                1.
            ),
            [0, 0, 0, 3]
        );
    }
}
