// Written for solidcorex. Apache-2.0.
//! What an edge or a vertex measurably needs on its stored geometry (row `PF2298`): the one
//! measuring path for an accuracy that is recorded but not measured (`Basis::Stated`, an
//! imported record's tolerance), read by the blend's band test (`scx-blend`
//! `insert::band_accuracy`, [`face_gap`]) and by the tightening of wide and stated accuracies
//! (`scx-repair` `tighten`, [`edge_need`] and [`vertex_need`]: the heal's last step and the
//! Boolean's `narrowed`).
//!
//! - [`face_gap`]: each face the edge bounds, the smaller certified upper bound of the curve's
//!   gap from the face's whole surface ([`curve_surface_gap`]) and of the gap of a use's lift
//!   from the curve ([`pcurve_edge_gap`]: the lift lies in the face); the largest over the
//!   faces. These are the check's two answers to "the edge lies on the face" (scx-check
//!   `gaps`). A search that ends short of its aim for any reason but the budget or a stop
//!   (a bracket cut as fine as floating point, a search inside the gap that failed) still
//!   bounds the gap from above, and that end is read.
//! - [`edge_need`]: the face gap; each end, the curve's end against its vertex
//!   ([`vertex_curve_gap`]) less the vertex's reach (09 §3: the two reaches add); at least
//!   the zone.
//! - [`vertex_need`]: each curve end at the vertex against its point, less that edge's reach;
//!   at least the zone.
//!
//! The caller says what an unsettled measure means: the blend refuses on a budget run out
//! or a stop, the tightening leaves the entity as it is (the pin's `continue`).

use std::collections::BTreeMap;

use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::Recorded;
use scx_num::units::Resolution;
use scx_surface::{
    Aim, Bracket, GapError, Short, curve_surface_gap, pcurve_edge_gap, vertex_curve_gap,
};

use crate::{Brep, Edge, EdgeShape, FaceId, UseGeom, VertexId};

/// How far an entity recording `recorded` may stand from its geometry: the recorded
/// accuracy, never less than the zone of `res` (finish's rule, 09 §3).
#[must_use]
pub fn reach(recorded: Option<&Recorded>, res: Resolution) -> f64 {
    let zone = res.zone().mm();
    recorded.map_or(zone, |r| r.acc.length().mm().max(zone))
}

/// Why a measure ended before it settled: the search's budget ran out, or the caller
/// stopped it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Unsettled {
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped it.
    Stopped,
}

/// The upper end of a gap search: the bracket reached where it ended short of `aim` for
/// any reason but the budget or a stop; `None` where nothing bounds it (a range not finite,
/// a procedural surface the search cannot read).
fn upper(r: Result<Bracket, GapError>) -> Result<Option<f64>, Unsettled> {
    match r {
        Ok(b) => Ok(Some(b.upper())),
        Err(GapError::Undecided { reached, why }) => match why {
            Short::Exhausted(x) => Err(Unsettled::Exhausted(x)),
            Short::Stopped => Err(Unsettled::Stopped),
            _ => Ok(Some(reached.upper())),
        },
        Err(_) => Ok(None),
    }
}

/// The largest certified distance of `edge`'s curve from a face it bounds, each face's the
/// smaller of its whole surface's gap and its uses' lifts' (see the [module](self)), each
/// searched to `width`; `None` for a collapsed edge, an edge with no use, or one face that
/// neither bounds.
///
/// # Errors
///
/// [`Unsettled`] when a search's budget runs out or `stop` is set.
pub fn face_gap(
    edge: Edge<'_>,
    width: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Unsettled> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let aim = Aim::Width(width);
    let mut faces: BTreeMap<FaceId, (crate::Face<'_>, f64)> = BTreeMap::new();
    for u in edge.uses() {
        let through_use = match u.geom() {
            UseGeom::Pcurve { curve: pc, .. } => upper(pcurve_edge_gap(
                u.face().surface(),
                pc,
                curve,
                interval,
                aim,
                budget,
                stop,
            ))?,
            UseGeom::Point(_) => None,
        };
        let best = &mut faces
            .entry(u.face().id())
            .or_insert_with(|| (u.face(), f64::INFINITY))
            .1;
        if let Some(g) = through_use {
            *best = best.min(g);
        }
    }
    let mut gap = None::<f64>;
    for (face, through_use) in faces.into_values() {
        let whole = upper(curve_surface_gap(
            curve,
            interval,
            face.surface(),
            aim,
            budget,
            stop,
        ))?;
        let g = whole.map_or(through_use, |w| w.min(through_use));
        if !g.is_finite() {
            return Ok(None);
        }
        gap = Some(gap.map_or(g, |a| a.max(g)));
    }
    Ok(gap)
}

/// The accuracy `edge` needs on its stored geometry, its ends held by their vertices'
/// reaches (see the [module](self)), each gap searched to `width`; `None` where a gap is not
/// bounded ([`face_gap`]'s `None` for an edge with a use, or an end not finite). An edge with
/// no use needs only its ends.
///
/// # Errors
///
/// [`Unsettled`] when a search's budget runs out or `stop` is set.
pub fn edge_need(
    edge: Edge<'_>,
    res: Resolution,
    width: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Unsettled> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let mut need = res.zone().mm();
    if edge.uses().next().is_some() {
        let Some(faces) = face_gap(edge, width, budget, stop)? else {
            return Ok(None);
        };
        need = need.max(faces);
    }
    for (v, at) in [(edge.start(), interval.min()), (edge.end(), interval.max())] {
        let Ok(gap) = vertex_curve_gap(v.point(), curve, at) else {
            return Ok(None);
        };
        need = need.max(gap.upper() - reach(v.accuracy(), res));
    }
    Ok(need.is_finite().then_some(need))
}

/// The accuracy vertex `v` of `body` needs: each curve end at it against its point, less
/// that edge's reach, at least the zone; `None` for a vertex at a collapsed edge or a use
/// collapsed to a point (held by the vertex's reach too), or an end not finite.
#[must_use]
pub fn vertex_need(body: &Brep, v: VertexId) -> Option<f64> {
    let res = body.resolution();
    let vx = body.vertex(v)?;
    let p = vx.point();
    let mut need = res.zone().mm();
    for e in vx.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        if e.uses().any(|u| matches!(u.geom(), UseGeom::Point(_))) {
            return None;
        }
        let re = reach(e.accuracy(), res);
        let [s, t] = e.ends();
        for (end, at) in [(s, interval.min()), (t, interval.max())] {
            if end == v {
                need = need.max(vertex_curve_gap(p, curve, at).ok()?.upper() - re);
            }
        }
    }
    need.is_finite().then_some(need)
}
