// Written for solidcorex. Apache-2.0.
//! Where a face's outline touches itself ([`outline_touch`]): what an offset that could not
//! keep a face's outline can be asked about (research 80 `OF3a`; the pin's `outline_touch`,
//! its #18568).

use scx_bodyq::BodyqError;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Accuracy;
use scx_num::vector3d::Point3;

/// A loop's vertex: its id, point and recorded accuracy (zero when none is recorded).
type Corner = (VertexId, Point3, Accuracy);

/// A vertex where a face's outline touches itself.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OutlineTouch {
    /// The face.
    pub face: FaceId,
    /// The vertex.
    pub vertex: VertexId,
    /// Its point.
    pub point: Point3,
}

/// The first vertex, face by face in id order, where a face's outline touches itself: a loop
/// through the vertex twice that is not a seam's end (a seam is an edge the loop uses twice),
/// or a vertex of one loop that is a vertex of another loop of the face, or lies on one of
/// its edges within the vertex's and the edge's accuracies (the resolution where none is
/// recorded). `None` when no outline touches itself.
///
/// The distance to an edge is the exact nearest point on its curve within its interval
/// ([`scx_bodyq::closest_to_point`]); an edge whose curve the read cannot invert (a NURBS
/// curve, today) is not touched, as in the pin.
///
/// # Errors
///
/// [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`] from the distances; a refusal or
/// defect of the read.
pub fn outline_touch(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OutlineTouch>, BodyqError> {
    let floor = Accuracy::of_zone(body.resolution().xsect());
    for face in body.faces() {
        let mut loops: Vec<(Vec<Corner>, Vec<EdgeId>)> = Vec::new();
        for lp in face.loops() {
            let (mut vertices, mut edges) = (Vec::new(), Vec::new());
            for u in lp.uses() {
                let v = u.start();
                let acc = v.accuracy().map_or(Accuracy::ZERO, |r| r.acc);
                vertices.push((v.id(), v.point(), acc));
                edges.push(u.edge().id());
            }
            for (n, &(v, point, _)) in vertices.iter().enumerate() {
                let again = vertices.iter().skip(n + 1).any(|w| w.0 == v);
                let seam_end = edges
                    .iter()
                    .zip(&vertices)
                    .any(|(e, w)| w.0 == v && edges.iter().filter(|&f| f == e).count() > 1);
                if again && !seam_end {
                    return Ok(Some(OutlineTouch {
                        face: face.id(),
                        vertex: v,
                        point,
                    }));
                }
            }
            loops.push((vertices, edges));
        }
        for (i, (vertices, _)) in loops.iter().enumerate() {
            for (j, (others, edges)) in loops.iter().enumerate() {
                if i == j {
                    continue;
                }
                for &(v, point, va) in vertices {
                    let found = OutlineTouch {
                        face: face.id(),
                        vertex: v,
                        point,
                    };
                    if others.iter().any(|w| w.0 == v) {
                        return Ok(Some(found));
                    }
                    for &e in edges {
                        let ea = body
                            .edge(e)
                            .and_then(scx_brep::Edge::accuracy)
                            .map_or(Accuracy::ZERO, |r| r.acc);
                        let near =
                            match scx_bodyq::closest_to_point(body, &[], &[e], point, budget, stop)
                            {
                                Ok(near) => near,
                                Err(BodyqError::Unsupported(_)) => continue,
                                Err(other) => return Err(other),
                            };
                        if near.is_some_and(|n| floor.max(va + ea).covers(n.distance)) {
                            return Ok(Some(found));
                        }
                    }
                }
            }
        }
    }
    Ok(None)
}
