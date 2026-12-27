// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/endpoint_incidence.rs`
// (pin 08ddd4cd09, #25630), which has no upstream. Changes: points are `Point2`; the map
// hashes with `scx_base::hash::FixedState`; the cell of a coordinate beyond `i64` saturates
// (the pin's `as` cast saturates the same way). Results unchanged.
//! Planar endpoint incidence through a tolerance grid, for degree-two boundary walks.
//!
//! The grid is only a candidate index: coincidence is the inclusive Euclidean distance test,
//! not cell identity or transitive clustering.

use std::collections::HashMap;

use scx_base::hash::FixedState;
use scx_num::fmath;
use scx_num::vector2d::Point2;

/// An index of labelled edge endpoints for degree-two boundary walks.
///
/// Labels identify edges, so both ends of a closed or very short edge count once. Queries
/// visit cells in coordinate order and endpoints in insertion order; results never depend on
/// the hash table's iteration order.
#[derive(Clone, Debug)]
pub struct EndpointIncidence2 {
    tolerance: f64,
    stations: HashMap<(i64, i64), Vec<(usize, Point2)>, FixedState>,
}

impl EndpointIncidence2 {
    /// Indexes the two endpoints of each labelled edge, with `tolerance` as the cell width.
    /// Callers supply a positive finite tolerance and finite points. No endpoint coordinate
    /// is rounded for the final distance test.
    pub fn new(edges: impl IntoIterator<Item = (usize, [Point2; 2])>, tolerance: f64) -> Self {
        let mut index = Self {
            tolerance,
            stations: HashMap::with_hasher(FixedState),
        };
        for (edge, endpoints) in edges {
            for point in endpoints {
                let cell = index.cell(point);
                index.stations.entry(cell).or_default().push((edge, point));
            }
        }
        index
    }

    /// The grid cell holding `point`.
    // The cell index is the floor of a coordinate over the tolerance; one beyond `i64`
    // saturates, as the pin's cast does, and its neighbours are still searched.
    #[allow(clippy::cast_possible_truncation)]
    fn cell(&self, point: Point2) -> (i64, i64) {
        (
            (point.x / self.tolerance).floor() as i64,
            (point.y / self.tolerance).floor() as i64,
        )
    }

    /// The two distinct edge labels incident at `point`, or `None` for any other degree. A
    /// third match stops the query, so a branch is never merged through.
    ///
    /// Coincidence is `hypot(dx, dy) <= tolerance`, which keeps its boundary rounding and its
    /// behaviour at very small distances (a squared distance would underflow). It is not
    /// transitive.
    #[must_use]
    pub fn degree_two(&self, point: Point2) -> Option<[usize; 2]> {
        let (x, y) = self.cell(point);
        let mut incidence = Vec::new();
        for dx in -1..=1 {
            for dy in -1..=1 {
                let key = (x.saturating_add(dx), y.saturating_add(dy));
                let Some(candidates) = self.stations.get(&key) else {
                    continue;
                };
                for &(edge, endpoint) in candidates {
                    if fmath::hypot(endpoint.x - point.x, endpoint.y - point.y) <= self.tolerance
                        && !incidence.contains(&edge)
                    {
                        incidence.push(edge);
                        if incidence.len() == 3 {
                            return None;
                        }
                    }
                }
            }
        }
        match incidence.as_slice() {
            &[one, two] => Some([one, two]),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    fn edge(id: usize, point: Point2) -> (usize, [Point2; 2]) {
        (id, [point, point])
    }

    #[test]
    fn endpoint_incidence_preserves_tolerance_and_distinct_edge_degree() {
        // Negative and positive cells meet across zero. Coincidence is inclusive, but not
        // transitive: the third edge is near the second, not the query.
        let index = EndpointIncidence2::new(
            [
                edge(7, p(-0.5, 0.)),
                edge(8, p(0.5, 0.)),
                edge(9, p(1.5, 0.)),
            ],
            1.,
        );
        assert_eq!(index.degree_two(p(-0.5, 0.)), Some([7, 8]));
        assert_eq!(index.degree_two(p(0.5, 0.)), None); // three distinct edges
        assert_eq!(index.degree_two(p(10., 0.)), None); // no edges
        assert_eq!(index.degree_two(p(-1.5, 0.)), None); // one edge, two ends

        // Sharing a cell does not imply coincidence: its diagonal is longer than the
        // tolerance. Closed edges still count once at the query.
        let index = EndpointIncidence2::new(
            [
                edge(1, p(0., 0.)),
                edge(2, p(0.5, 0.)),
                edge(3, p(0.9, 0.9)),
            ],
            1.,
        );
        assert_eq!(index.degree_two(p(0., 0.)), Some([1, 2]));

        // Keep hypot semantics: a squared distance would underflow to zero here.
        let index =
            EndpointIncidence2::new([edge(1, p(0., 0.)), edge(2, p(0.8e-200, 0.8e-200))], 1e-200);
        assert_eq!(index.degree_two(p(0., 0.)), None);
    }

    #[test]
    fn endpoint_incidence_matches_pairwise_distance_queries() {
        // Distinct labelled edges with nearby endpoints: the index against the plain scan,
        // grid boundaries included.
        let edges: Vec<_> = (0..1200_u32)
            .map(|i| {
                let a = p(f64::from(i % 40) * 2. - 40., f64::from(i / 40) * 4. - 60.);
                (i as usize, [a, p(a.x + 0.75, a.y + 0.25)])
            })
            .collect();
        let index = EndpointIncidence2::new(edges.iter().copied(), 1.);
        for (_, endpoints) in &edges {
            for point in endpoints {
                for offset in [-1., -0.25, 0., 0.25, 1.] {
                    let point = p(point.x + offset, point.y);
                    let expected: Vec<_> = edges
                        .iter()
                        .filter(|(_, ends)| {
                            ends.iter()
                                .any(|q| fmath::hypot(q.x - point.x, q.y - point.y) <= 1.)
                        })
                        .map(|(id, _)| *id)
                        .collect();
                    let actual = index.degree_two(point).map(|mut ids| {
                        ids.sort_unstable();
                        ids
                    });
                    let expected = match expected.as_slice() {
                        &[a, b] => Some([a, b]),
                        _ => None,
                    };
                    assert_eq!(actual, expected);
                }
            }
        }
    }
}
