// Written for solidcorex. Apache-2.0.
//! [`wireframe`]: a body's vertices and edge polylines, the part of its [`Mesh`] every face
//! shares.

use core::convert::Infallible;

use scx_brep::{Brep, Edge, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, DecisionSite, Proofs};

use crate::MAX_ANGLE_BOUNDARY;
use crate::edge::{EdgeSamples, insert_parameters, sample_edge_for};
use crate::error::{TessDefect, TessError, TessRefusal};
use crate::grid::{Cells, Grids};
use crate::ids::edge_index;
use crate::mesh::{EdgePolyline, Mesh};
use crate::spec::TessSpec;
use crate::stats::RefusedEdge;
use scx_tess_model::EdgeIndex;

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
    refused: Option<&mut Vec<RefusedEdge>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, Vec<Vec<f64>>), TessError> {
    wire_levels_for(
        None,
        body,
        spec,
        meshed,
        grids,
        stations,
        refused,
        Proofs::Prove,
        None,
        budget,
        stop,
    )
    .map(|w| (w.mesh, w.params))
}

/// A wireframe and what [`wire_levels_for`] found making it.
pub(crate) struct Leveled {
    /// The wireframe.
    pub(crate) mesh: Mesh,
    /// Its sample parameters ([`wire`]).
    pub(crate) params: Vec<Vec<f64>>,
    /// Each face slot's relaxed level.
    pub(crate) levels: Vec<u8>,
    /// The crowded-face decision site's mark ([`Basis::Decided`] of
    /// [`Owed::RelaxedAngle`](scx_num::cert::Owed::RelaxedAngle)) where its sampled arm
    /// chose the levels; `None` where every level is 0 by the mode.
    pub(crate) relaxed_basis: Option<Basis>,
    /// The edges of its polylines whose chord was measured, not proved (each owing
    /// [`Owed::SampledEdgeChord`](scx_num::cert::Owed::SampledEdgeChord)), in edge order.
    pub(crate) sampled_edges: Vec<EdgeIndex>,
    /// The edges of its polylines with too few segments ([`EdgeSamples::is_short`]), in edge
    /// order.
    pub(crate) short_edges: Vec<EdgeIndex>,
    /// Their edge chord bound site's mark ([`Basis::Deferred`] of
    /// [`Owed::SampledEdgeChord`](scx_num::cert::Owed::SampledEdgeChord)); `None` where
    /// [`Leveled::sampled_edges`] is empty.
    pub(crate) edges_basis: Option<Basis>,
}

/// [`wire_for`], with each face slot's relaxed level beside it: the crowded-face decision site
/// (`DecisionSite::RelaxedAngle`, row PF3222) under the mode `relax`, whose sampled arm is
/// [`sampled::relax_crowded_faces`] (under [`Proofs::Sample`], where the spec asks an angle;
/// every level 0 otherwise):
/// its faces' meshes are held to [`TessSpec::relaxed`] at that level, so a face never cuts the
/// edges a crowded face's relaxing left coarse back to the full turning bound.
#[allow(clippy::too_many_arguments)]
pub(crate) fn wire_levels_for(
    executor: Option<&dyn scx_algo::executor::Executor>,
    body: &Brep,
    spec: &TessSpec,
    meshed: impl Fn(FaceId) -> bool + Copy,
    grids: &Grids,
    stations: &[Vec<f64>],
    mut refused: Option<&mut Vec<RefusedEdge>>,
    relax: Proofs,
    mut cache: Option<&mut crate::DisplayCache>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Leveled, TessError> {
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
    let all: Vec<_> = body.edges().collect();
    let mut sampled: Vec<Result<EdgeSamples, TessError>> = Vec::with_capacity(all.len());
    if let Some(c) = cache.as_deref_mut() {
        c.start_wire(body, spec);
    }
    let mut next = Vec::new();
    if let Some(exec) = executor
        && budget.limit() == u64::MAX
        && let Some(cache) = cache.as_deref()
        && !stop.is_set()
    {
        // Long spline edges and sets of medium-sized ones can both
        // dominate the first wire, before there are derivative bounds
        // to replay. Count the joint work, stopping at the scheduling
        // threshold. The threshold concerns parallelism only. A line
        // carrying a spline pcurve then joins the same batch.
        let mut controls = 0_usize;
        let large = all.iter().any(|e| {
            let scx_brep::EdgeShape::Curve {
                curve: scx_curve::Curve::Nurbs(c),
                ..
            } = e.shape()
            else {
                return false;
            };
            let n = c.points().len();
            controls = controls.saturating_add(n);
            n > 32 || controls >= 128
        });
        if large {
            let heavy: Vec<_> = all
                .iter()
                .enumerate()
                .filter_map(|(i, e)| {
                    let spline = matches!(
                        e.shape(),
                        scx_brep::EdgeShape::Curve {
                            curve: scx_curve::Curve::Nurbs(_),
                            ..
                        }
                    ) || e.uses().any(|u| {
                        matches!(
                            u.geom(),
                            scx_brep::UseGeom::Pcurve {
                                curve: scx_curve::Curve2::Nurbs(_),
                                ..
                            }
                        )
                    });
                    spline.then_some(i)
                })
                .collect();
            if heavy.len() >= 2 {
                let mut active = vec![false; body.face_slots()];
                for f in body.faces() {
                    if let Some(v) = active.get_mut(f.id().index()) {
                        *v = meshed(f.id());
                    }
                }
                let active = |id: FaceId| active.get(id.index()).copied().unwrap_or(false);
                let mut charts = std::collections::BTreeMap::new();
                for &j in &heavy {
                    let Some(edge) = all.get(j) else {
                        continue;
                    };
                    if let scx_brep::EdgeShape::Curve {
                        curve: scx_curve::Curve::Nurbs(c),
                        ..
                    } = edge.shape()
                        && c.points().len() > 256
                    {
                        let key = std::sync::Arc::as_ptr(c) as usize;
                        charts
                            .entry(key)
                            .and_modify(|v: &mut Option<_>| {
                                v.get_or_insert_with(|| {
                                    std::sync::Arc::new(crate::edge::Common::new(c))
                                });
                            })
                            .or_insert(None);
                    }
                }
                next = scx_algo::executor::map(exec, heavy.len(), |i| {
                    let mut local = cache.clone();
                    let mut work = Budget::unlimited();
                    let rank = *heavy.get(i)?;
                    let edge = *all.get(rank)?;
                    if let scx_brep::EdgeShape::Curve {
                        curve: scx_curve::Curve::Nurbs(c),
                        ..
                    } = edge.shape()
                    {
                        local.wires.shared = charts
                            .get(&(std::sync::Arc::as_ptr(c) as usize))
                            .cloned()
                            .flatten();
                    }
                    let value = sample_edge_for(
                        edge,
                        spec,
                        active,
                        Some(grids),
                        grids.edges(),
                        Some((&mut local, rank)),
                        &mut work,
                        stop,
                    );
                    Some((rank, value, work.used(), local))
                })
                .and_then(|jobs| jobs.into_iter().collect::<Option<Vec<_>>>())
                .unwrap_or_default();
            }
        }
    }
    let mut ready = next.into_iter().peekable();
    for (rank, &e) in all.iter().enumerate() {
        if let Some((_, value, cost, local)) = ready.next_if(|item| item.0 == rank) {
            stop.check()?;
            if let Some(c) = cache.as_deref_mut() {
                c.absorb_samples(&local);
            }
            budget.charge(cost)?;
            match value {
                Err(e) if e.ends_run() || refused.is_none() => return Err(e),
                s => sampled.push(s),
            }
            continue;
        }
        let previous = cache.as_deref_mut().map(|c| (c, rank));
        match sample_edge_for(
            e,
            spec,
            meshed,
            Some(grids),
            grids.edges(),
            previous,
            budget,
            stop,
        ) {
            Err(e) if e.ends_run() || refused.is_none() => return Err(e),
            s => sampled.push(s),
        }
    }
    // The crowded-face decision site (PF3222): the pin relaxes a face's turning bound by the
    // segment counts its sampled edges give; Prove and Defer keep the asked angle on every
    // face. Chosen up front: only where the spec asks an angle and a meshed face is crowded
    // (the pin's first round), so a plan that relaxes nothing owes nothing.
    let at = Crowd {
        body,
        spec,
        grids,
        all: &all,
        stop,
    };
    let levels = relax.fork_decision_when(
        DecisionSite::RelaxedAngle,
        &mut (&mut sampled, &mut *budget),
        at,
        |(out, _), at| Ok(spec.angle().is_some() && crowded(at, meshed, out)),
        |_, _| Ok::<_, Infallible>(Ok(vec![0; body.face_slots()])),
        |(out, budget), lic, at| sampled::relax_crowded_faces(lic, &at, meshed, out, budget),
    );
    let levels = match levels {
        Ok(levels) => levels,
        Err(never) => match never {},
    };
    let mut relaxed_basis = None;
    let levels = levels.settle_with(|m| relaxed_basis = Some(m.site().basis()))?;
    let mut edges = Vec::with_capacity(all.len());
    let mut params = Vec::with_capacity(all.len());
    let mut sampled_edges = Vec::new();
    let mut short_edges = Vec::new();
    let mut edges_basis = None;
    for (e, samples) in all.into_iter().zip(sampled) {
        let id = e.id();
        let sampled = samples.and_then(|mut samples| {
            if let Some(at) = stations.get(id.index()).filter(|s| !s.is_empty()) {
                insert_parameters(e, &mut samples, at, spec.resolution().zone().mm())?;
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
        if let Some(basis) = samples.basis() {
            sampled_edges.push(edge_index(id));
            edges_basis = Some(basis);
        }
        if samples.is_short() {
            short_edges.push(edge_index(id));
        }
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
    sampled_edges.sort_unstable();
    short_edges.sort_unstable();
    Ok(Leveled {
        mesh,
        params,
        levels,
        relaxed_basis,
        sampled_edges,
        short_edges,
        edges_basis,
    })
}

/// The sampled arm of the crowded-face decision site (`DecisionSite::RelaxedAngle`, row
/// PF3222).
mod sampled {
    use core::convert::Infallible;

    use scx_brep::{Brep, Edge, EdgeShape, FaceId};
    use scx_curve::Curve;
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Licence, Unproved};

    use crate::edge::{EdgeSamples, sample_edge_for};
    use crate::error::TessError;
    use crate::grid::Grids;
    use crate::spec::TessSpec;
    use crate::{MAX_ANGLE_BOUNDARY, MAX_RELAX};

    use super::Crowd;

    /// Bounded work for the turning bound (the pin's `relax_crowded_faces`), the sampled arm of
    /// the crowded-face decision site (`DecisionSite::RelaxedAngle`; under Prove and Defer
    /// nothing is relaxed), each face it reaches named in `PlanStats::relaxed_faces`:
    /// a meshed face whose
    /// boundary takes more than [`MAX_ANGLE_BOUNDARY`] segments has its curved edges sampled again
    /// under [`TessSpec::relaxed`], one level more each round up to [`MAX_RELAX`], so a plate with
    /// a thousand small holes is not a hundred times the work to draw each hole round. The chord
    /// still holds; only the turning bound is let go. An edge keeps one set of samples for both
    /// its faces, at the coarser of their levels, so every rim of a crowded face gets the same
    /// share whatever the order of the faces. An edge whose coarser sampling is refused keeps the
    /// finer samples it has, as the pin's does; running out of budget or being stopped ends it.
    /// Gives each face slot's level: the most of its edges', 0 for a face none of whose edges was
    /// relaxed (every face when the spec has no turning bound).
    ///
    /// Its `Result` is the fork's arm shape; the refusal it may give rides inside the
    /// unproved value.
    #[allow(clippy::too_many_arguments, clippy::unnecessary_wraps)]
    pub(super) fn relax_crowded_faces(
        lic: &Licence<'_>,
        at: &Crowd<'_, '_>,
        meshed: impl Fn(FaceId) -> bool + Copy,
        sampled: &mut [Result<EdgeSamples, TessError>],
        budget: &mut Budget,
    ) -> Result<Unproved<Result<Vec<u8>, TessError>>, Infallible> {
        let Crowd {
            body,
            spec,
            grids,
            all,
            stop,
        } = *at;
        Ok(lic.unproved(levels(
            lic, body, spec, meshed, grids, all, sampled, budget, stop,
        )))
    }

    /// [`relax_crowded_faces`]'s levels; its `Result` is the budget's refusal, which rides
    /// inside the unproved value.
    #[allow(clippy::too_many_arguments)]
    fn levels(
        _: &Licence<'_>,
        body: &Brep,
        spec: &TessSpec,
        meshed: impl Fn(FaceId) -> bool + Copy,
        grids: &Grids,
        all: &[Edge<'_>],
        sampled: &mut [Result<EdgeSamples, TessError>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<u8>, TessError> {
        let mut faces = vec![0u8; body.face_slots()];
        if spec.angle().is_none() {
            return Ok(faces);
        }
        let slot: Vec<Option<usize>> = {
            let mut slot = vec![None; body.edge_slots()];
            for (k, e) in all.iter().enumerate() {
                if let Some(s) = slot.get_mut(e.id().index()) {
                    *s = Some(k);
                }
            }
            slot
        };
        let boundaries: Vec<(FaceId, Vec<usize>)> = body
            .faces()
            .filter(|f| meshed(f.id()))
            .map(|f| {
                (
                    f.id(),
                    f.uses()
                        .filter_map(|u| slot.get(u.edge().id().index()).copied().flatten())
                        .collect(),
                )
            })
            .collect();
        let curved = |k: usize| {
            all.get(k).is_some_and(|e| {
                matches!(e.shape(), EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Line(_)))
            })
        };
        let segments =
            |s: &Result<EdgeSamples, TessError>| s.as_ref().map_or(0, |s| s.points().len() + 1);
        let mut level = vec![0u8; all.len()];
        for l in 1..=MAX_RELAX {
            let mut crowded: Vec<usize> = boundaries
                .iter()
                .filter(|(_, es)| {
                    es.iter()
                        .map(|&k| sampled.get(k).map_or(0, segments))
                        .sum::<usize>()
                        > MAX_ANGLE_BOUNDARY
                })
                .flat_map(|(_, es)| es.iter().copied())
                .filter(|&k| level.get(k).is_some_and(|v| *v < l) && curved(k))
                .collect();
            crowded.sort_unstable();
            crowded.dedup();
            if crowded.is_empty() {
                break;
            }
            let relaxed = spec.relaxed(l);
            for k in crowded {
                let (Some(&e), Some(out)) = (all.get(k), sampled.get_mut(k)) else {
                    continue;
                };
                if out.is_ok() {
                    match sample_edge_for(
                        e,
                        &relaxed,
                        meshed,
                        Some(grids),
                        grids.edges(),
                        None,
                        budget,
                        stop,
                    ) {
                        Ok(s) => *out = Ok(s),
                        Err(e) if e.ends_run() => return Err(e),
                        Err(_) => {}
                    }
                }
                if let Some(v) = level.get_mut(k) {
                    *v = l;
                }
            }
        }
        for (f, es) in &boundaries {
            if let Some(slot) = faces.get_mut(f.index()) {
                *slot = es
                    .iter()
                    .filter_map(|&k| level.get(k).copied())
                    .max()
                    .unwrap_or(0);
            }
        }
        Ok(faces)
    }
}

/// What the crowded-face decision site reads ([`wire_levels_for`]): the body, the spec, its
/// grids, every edge of the body in order, and the stop.
struct Crowd<'a, 'b> {
    body: &'a Brep,
    spec: &'a TessSpec,
    grids: &'a Grids,
    all: &'a [Edge<'b>],
    stop: &'a Stop,
}

/// Whether a face `meshed` keeps is bounded by more than [`MAX_ANGLE_BOUNDARY`] segments of
/// `sampled` (the samples of `at`'s edges, in order): the crowded-face rule's first round, read
/// before its decision site's arm runs. A refused edge counts no segments.
fn crowded(
    at: &Crowd<'_, '_>,
    meshed: impl Fn(FaceId) -> bool,
    sampled: &[Result<EdgeSamples, TessError>],
) -> bool {
    let Crowd { body, all, .. } = *at;
    let mut segments = vec![0usize; body.edge_slots()];
    for (e, s) in all.iter().zip(sampled) {
        if let (Some(n), Ok(s)) = (segments.get_mut(e.id().index()), s) {
            *n = s.points().len() + 1;
        }
    }
    body.faces().filter(|f| meshed(f.id())).any(|f| {
        f.uses()
            .filter_map(|u| segments.get(u.edge().id().index()))
            .sum::<usize>()
            > MAX_ANGLE_BOUNDARY
    })
}

fn too_fine(edge: EdgeId, needed: usize) -> TessError {
    TessError::Refused(TessRefusal::TooFine {
        edge: edge_index(edge),
        needed: needed as f64,
    })
}
