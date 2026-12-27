// Written for solidcorex. Apache-2.0.
//! Which walls of two rounds that share none meet across the other edges at their corner (row
//! `PF10238`).

use scx_brep::{Brep, FaceId, VertexId};

/// The walls of `a` and `b` that meet across an edge at `v`, by their places: one of `a` with
/// one of `b`, each once, `a`'s first wall first. Only the edges that end at `v` count: two walls
/// may meet again further off, along the same edge past a notch or along one more on the line
/// their planes share. Two distinct edges at `v` between the same two walls disqualify that match,
/// not the whole corner. `None` where no pairing holds at `v`, or both do.
pub(super) fn pairs(
    body: &Brep,
    v: VertexId,
    [a, b]: [[FaceId; 2]; 2],
) -> Option<[(usize, usize); 2]> {
    let at = body.vertex(v)?;
    let meet = |f: FaceId, g: FaceId| {
        let mut on: Vec<_> = at
            .edges()
            .filter(|e| [f, g].iter().all(|w| e.fins().any(|fin| fin.face == *w)))
            .map(scx_brep::Edge::id)
            .collect();
        on.sort_unstable();
        on.dedup();
        on.len() == 1
    };
    let ([a0, a1], [b0, b1]) = (a, b);
    match (meet(a0, b0) && meet(a1, b1), meet(a0, b1) && meet(a1, b0)) {
        (true, false) => Some([(0, 0), (1, 1)]),
        (false, true) => Some([(0, 1), (1, 0)]),
        _ => None,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, FaceId, VertexId};
    use scx_num::vector3d::Point3;

    use super::pairs;
    use crate::corner::shared_edge;

    /// Two walls lean in under a turn of 0.6 at the origin and two over it. In front of the
    /// second lower wall stands a lump, the first lower wall and the second upper one its
    /// sides: they meet along its ridge, from 2 mm off the vertex on, as well as each at it.
    /// The walls pair across the two edges at the vertex, in whatever order each round names
    /// them; a pair named twice and a vertex of the ridge give none.
    #[test]
    fn walls_that_meet_again_further_off_pair_across_the_edges_at_the_vertex() {
        const K: f64 = 0.6;
        const X: f64 = 7.0;
        // the walls' `y` for each unit down, and up
        let (down, up) = (-0.9 / 2.1, -1.5 / 1.7);
        let p = Point3::new;
        // the ridge is where the two planes meet; the pocket's side cuts `y = 0` at 4 mm along
        // the edge and 1.5 mm down the wall
        let ridge = |z: f64| p((up * z - -down * z) / K, -down * z, z);
        let near = {
            let one = ridge(-1.0);
            ridge(-1.0 / (one.x / 4.0 + 1.0 / 1.5))
        };
        let on_high = |x: f64, z: f64| p(x, up * z - K * x, z);
        let points = [
            p(0.0, 0.0, 0.0),
            // the near end's section
            p(-X, 0.0, 0.0),
            p(-X, up * 1.7, 1.7),
            p(-X, -5.0, 1.7),
            p(-X, -5.0, -2.1),
            p(-X, -0.9, -2.1),
            // over and under the turn
            p(0.0, up * 1.7, 1.7),
            p(0.0, -5.0, 1.7),
            p(0.0, -5.0, -2.1),
            // the far end's
            on_high(X, 1.7),
            p(X, -5.0 - K * X, 1.7),
            p(X, -5.0 - K * X, -2.1),
            on_high(X, -2.1),
            // the pocket and the ridge
            p(4.0, -4.0 * K, 0.0),
            p(0.0, down * 1.5, -1.5),
            near,
            ridge(-2.1),
        ];
        let rings: [&[usize]; 12] = [
            &[5, 1, 0, 14, 15, 16],
            &[1, 2, 6, 0],
            &[0, 6, 9, 12, 16, 15, 13],
            &[14, 0, 13],
            &[14, 13, 15],
            &[1, 5, 4, 3, 2],
            &[9, 10, 11, 12],
            &[2, 3, 7, 6],
            &[6, 7, 10, 9],
            &[3, 4, 8, 7],
            &[7, 8, 11, 10],
            &[4, 5, 16, 12, 11, 8],
        ];
        let doc = Document::default();
        let body = scx_make::polyhedron(&points, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let vertex = |q: Point3| -> VertexId {
            body.vertices()
                .find(|v| (v.point() - q).length() < 1e-9)
                .unwrap()
                .id()
        };
        // the one face whose every corner is among `ring`'s
        let face = |ring: &[usize]| -> FaceId {
            body.faces()
                .find(|f| {
                    ring.iter().all(|&i| {
                        points.get(i).is_some_and(|q| {
                            f.loops().flat_map(scx_brep::Loop::uses).any(|u| {
                                u.edge()
                                    .ends()
                                    .into_iter()
                                    .filter_map(|v| body.vertex(v))
                                    .any(|v| (v.point() - *q).length() < 1e-9)
                            })
                        })
                    })
                })
                .unwrap()
                .id()
        };
        let [a_low, a_high, b_high, b_low] =
            [&rings[0], &rings[1], &rings[2], &rings[3]].map(|r| face(r));
        let v = vertex(points[0]);
        assert!(shared_edge(&body, a_low, b_high).is_some());
        assert!(shared_edge(&body, a_low, b_low).is_some());
        for (a, b, want) in [
            ([a_low, a_high], [b_low, b_high], Some([(0, 0), (1, 1)])),
            ([a_low, a_high], [b_high, b_low], Some([(0, 1), (1, 0)])),
            ([a_high, a_low], [b_low, b_high], Some([(0, 1), (1, 0)])),
            ([a_high, a_low], [b_high, b_low], Some([(0, 0), (1, 1)])),
            ([a_low, a_high], [b_low, b_low], None),
            ([a_low, a_low], [b_low, b_low], None),
        ] {
            assert_eq!(pairs(&body, v, [a, b]), want, "{a:?} {b:?}");
        }
        let on_ridge = vertex(near);
        assert_eq!(
            pairs(&body, on_ridge, [[a_low, a_high], [b_low, b_high]]),
            None
        );
    }
}
