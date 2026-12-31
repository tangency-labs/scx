// Written for solidcorex. Apache-2.0.
//! Step 1: the boundary entity a point lies on, if any.

use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceSide, ShellId, UvSide, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;

use crate::error::BodyqError;
use crate::geom::{coincidence, edge_foot, face_foot, may_reach, recorded};

/// What is asked of a point near the boundary.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Asked {
    /// Where the point itself is: on a vertex, else an edge, else a face.
    Point,
    /// The vertex or edge the point itself is on: no face's foot is searched.
    Rim,
    /// Where the open stretch or piece the point was taken from lies: on an edge, else a face.
    /// A vertex holds a point, never a stretch, so none is an answer.
    Witness,
}

/// The vertex, else the edge, else the face `p` lies on within coincidence, each the lowest
/// id of its dimension; `None` when it lies on none.
///
/// The candidates are the faces whose box holds `p`, and their edges and vertices.
/// A face box includes the rim's records (research 98). A face counts when its foot's uv
/// is `Inside` it. A foot only `Near` the face's boundary gives `On` through that boundary's
/// edge, when the edge is within coincidence (72 §12.4 row 2). A wire edge or a lone
/// vertex bounds no face and is not found.
///
/// Read of the faces of the shell `only` alone, every face when `None`, for what is `asked`:
/// `None` too where the point is on none of the kinds that can answer it.
pub(crate) fn on_kinds(
    body: &Brep,
    only: Option<ShellId>,
    p: Point3,
    asked: Asked,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Entity>, BodyqError> {
    let Some(pt) = Extent3d::from_point(p) else {
        return Ok(None);
    };
    let mut on_face = None;
    let mut edges: Vec<EdgeId> = Vec::new();
    for face in body.faces_meeting(pt) {
        stop.check()?;
        if only.is_some_and(|s| {
            FaceSide::BOTH
                .into_iter()
                .all(|side| face.shell(side).id() != s)
        }) {
            continue;
        }
        if face
            .bounding_box()
            .is_some_and(|b| !b.contains_point(p, 0.0))
        {
            continue;
        }
        if asked == Asked::Witness {
            // Only this read does not need the end vertices on their own records.
            let holds = |b: &Extent3d| b.contains_point(p, 0.0);
            face.rim_candidates::<BodyqError>(&mut edges, holds, budget, stop)?;
        } else {
            edges.extend(face.uses().map(|u| u.edge().id()));
        }
        if asked == Asked::Rim || on_face.is_some() {
            continue;
        }
        // The face's own accuracy: a point near a boundary entity is found through that
        // edge's or vertex's record below, which win over the face (research 98, PF2329 S3).
        let c = coincidence(body, face.accuracy());
        // perf: a point in the hollow of a NURBS face is nearly as far from all of it, where the
        // search for its nearest point is dear; that it is farther than `c` is a box or two.
        if face
            .surface()
            .all_farther_than(p, c, budget, stop)
            .map_err(|e| BodyqError::of_surface(e, face.id()))?
        {
            continue;
        }
        let foot = face_foot(face, p, budget, stop)?;
        if foot.distance <= c && foot.side == Some(UvSide::Inside) {
            // Faces come in id order, so the first is the lowest.
            on_face = Some(face.id());
        }
    }
    edges.sort_unstable();
    edges.dedup();
    let mut on_edge = None;
    let mut on_vertex: Option<VertexId> = None;
    for id in edges {
        let Some(edge) = body.edge(id) else { continue };
        // A curve box covers its own record. Either end can reach farther.
        // Keep the lowest matching id without sorting a second list of the whole rim.
        let ends = (asked != Asked::Witness).then(|| edge.ends());
        for end in ends.into_iter().flatten() {
            if on_vertex.is_some_and(|best| best <= end) {
                continue;
            }
            let Some(v) = body.vertex(end) else { continue };
            if within_box_band(v.point(), p, coincidence(body, recorded(v.accuracy()))) {
                on_vertex = Some(end);
            }
        }
        if on_edge.is_some()
            || edge
                .bounding_box()
                .is_some_and(|b| !b.contains_point(p, 0.0))
        {
            continue;
        }
        let c = coincidence(body, recorded(edge.accuracy()));
        // A traced edge's foot is a search over every span: first rule out, by its spans'
        // control boxes, an edge that cannot come within coincidence.
        if let EdgeShape::Curve { curve, interval } = edge.shape()
            && !may_reach(curve, interval, c, budget, |b| b.contains_point(p, 0.0))?
        {
            continue;
        }
        if let Some((_, _, d)) = edge_foot(edge, p, budget, stop)?
            && d <= c
        {
            on_edge = Some(id);
        }
    }
    Ok(on_vertex
        .map(Entity::Vertex)
        .or_else(|| on_edge.map(Entity::Edge))
        .or_else(|| on_face.map(Entity::Face)))
}

/// Whether `p` lies on the vertex at `v` within `c` along each axis: the pin's rule
/// (`BrepQuery::point_3d_classify`'s boundary solve, `TopologySolver::brep_point_solve`). Its
/// tree walk keeps a vertex whose point lies in the query point's box grown by the zone
/// (`TopologySolver::may_contain_answer`, `SolverOperation::Intersect`), and
/// `LocalSolver::solve_point_vertex` checks nothing more for an intersect, so a point up to
/// `c` off along every axis at once (`c` times the square root of 3 away) is on the vertex.
/// docs/12 `vertex-box-band`: the pin's band, carried for parity; a Euclidean band is the
/// later choice (PF row there).
fn within_box_band(v: Point3, p: Point3, c: f64) -> bool {
    let d = v - p;
    d.x.abs() <= c && d.y.abs() <= c && d.z.abs() <= c
}
