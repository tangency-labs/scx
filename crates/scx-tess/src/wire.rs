// Written for solidcorex. Apache-2.0.
//! [`wireframe`]: a body's vertices and edge polylines, the part of its [`Mesh`] every face
//! shares.

use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};

use crate::edge::{insert_parameters, sample_edge_for};
use crate::error::{TessDefect, TessError, TessRefusal};
use crate::grid::{Cells, Grids};
use crate::ids::edge_index;
use crate::mesh::{EdgePolyline, Mesh};
use crate::spec::TessSpec;
use crate::stats::RefusedEdge;

/// The vertices and edge polylines of `body` under `spec`, with no triangles: the points a
/// face's triangulation must use on its boundary.
///
/// `positions` holds the live vertices in id order, then each live edge's samples
/// ([`sample_edge`](crate::sample_edge)) in edge id order. Each polyline starts at its start vertex's index and
/// ends at its end vertex's, so a closed edge's starts and ends at one index.
///
/// # Errors
///
/// [`TessRefusal::Resolution`] for a body of another resolution than the spec's;
/// [`TessRefusal::TooFine`] when the points outgrow a `u32` index; otherwise as
/// [`sample_edge`](crate::sample_edge).
pub fn wireframe(
    body: &Brep,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, TessError> {
    wire(body, spec, &Grids::proved(body, Cells::OnAsk), budget, stop).map(|(mesh, _)| mesh)
}

/// [`wireframe`], with each polyline's sample parameters beside it (`params[i]` for
/// `mesh.edges[i]`, its interior points' curve parameters): where a face's pcurve of the
/// edge is evaluated for the points' `uv`.
pub(crate) fn wire(
    body: &Brep,
    spec: &TessSpec,
    grids: &Grids,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, Vec<Vec<f64>>), TessError> {
    wire_for(body, spec, |_| true, grids, &[], None, budget, stop)
}

/// [`wire`] for the faces `meshed` keeps ([`sample_edge_for`]). With `refused`, an edge that
/// cannot be sampled is left out (no polyline) and named there, so the rest is still
/// sampled; running out of budget or being stopped still ends it. `stations[e]`, for the
/// edge of slot `e`, are parameters each made a sample of it ([`insert_parameters`]): display
/// guides' stations on it (none for a slot past the list).
#[allow(clippy::too_many_arguments)]
pub(crate) fn wire_for(
    body: &Brep,
    spec: &TessSpec,
    meshed: impl Fn(FaceId) -> bool + Copy,
    grids: &Grids,
    stations: &[Vec<f64>],
    mut refused: Option<&mut Vec<RefusedEdge>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, Vec<Vec<f64>>), TessError> {
    spec.check(body.resolution())?;
    let mut index: Vec<Option<u32>> = vec![None; body.vertex_slots()];
    let mut positions = Vec::with_capacity(body.vertices().len());
    for v in body.vertices() {
        // Vertex ids are `u32`, so a rank among the live ones fits too.
        let at = positions.len() as u32;
        if let Some(slot) = index.get_mut(v.id().index()) {
            *slot = Some(at);
        }
        positions.push(v.point());
    }
    let mut edges = Vec::with_capacity(body.edges().len());
    let mut params = Vec::with_capacity(body.edges().len());
    for e in body.edges() {
        let id = e.id();
        let sampled =
            sample_edge_for(e, spec, meshed, Some(grids), budget, stop).and_then(|mut samples| {
                if let Some(at) = stations.get(id.index()).filter(|s| !s.is_empty()) {
                    insert_parameters(e, &mut samples, at)?;
                }
                let [start, end] = e.ends().map(|v| index.get(v.index()).copied().flatten());
                let (Some(start), Some(end)) = (start, end) else {
                    return Err(TessError::Defect(TessDefect::Unindexed {
                        edge: edge_index(id),
                    }));
                };
                let after = positions.len() + samples.points().len();
                if u32::try_from(after).is_err() {
                    return Err(too_fine(id, after));
                }
                Ok((samples, start, end))
            });
        let (samples, start, end) = match (sampled, refused.as_deref_mut()) {
            (Ok(s), _) => s,
            (Err(reason), Some(list)) if !reason.ends_run() => {
                list.push(RefusedEdge {
                    edge: edge_index(id),
                    reason,
                });
                continue;
            }
            (Err(e), _) => return Err(e),
        };
        let base = positions.len();
        let after = base + samples.points().len();
        let mut points = Vec::with_capacity(samples.points().len() + 2);
        points.push(start);
        points.extend((base..after).map(|i| i as u32));
        points.push(end);
        positions.extend_from_slice(samples.points());
        edges.push(EdgePolyline {
            edge: edge_index(id),
            points,
            chord: samples.chord(),
        });
        params.push(samples.params().to_vec());
    }
    let mesh = Mesh {
        positions,
        triangles: Vec::new(),
        normals: Vec::new(),
        face_of: Vec::new(),
        edges,
        chord_bound: Vec::new(),
    };
    Ok((mesh, params))
}

fn too_fine(edge: EdgeId, needed: usize) -> TessError {
    TessError::Refused(TessRefusal::TooFine {
        edge: edge_index(edge),
        needed: needed as f64,
    })
}
