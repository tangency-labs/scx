// Written for solidcorex. Apache-2.0.
//! A chamfer of held distances that narrows into an end where its walls turn tangent (ruling
//! D75, row `PF5703`), blended on its edge cut where it starts to narrow (row `PF1992`).
//!
//! Up to there its feet stand at their distances, past it at the ends of the widest chord clear
//! of the walls: the rails turn a corner between the two, by about `d / R` on a bar of radius
//! `R`, and so does the face between them. That is a crease of the chamfer itself, no seam of a
//! support, so it is an edge between two of its faces, as a law's corner is
//! ([`crate::law_split`]); left inside one face it was a kink in both of that face's rails.
//!
//! Only the direction breaks there, not the width: the whole distance is itself the widest chord
//! at the station where the two meet. Where neither rail turns by more than the angle two faces
//! are told smooth by, there is no crease and the face stays one.
//!
//! Where it starts is the trace's own reading of the edge alone
//! ([`scx_surface::blend::Blend::narrows_from`]), sampled as the chamfer is. An edge with a tangent
//! end that does not trace alone, or cannot be cut where the reading says, is not cut: the blend
//! answers as it would have, and a crease may then lie inside one of its faces. That face owes
//! [`scx_num::cert::Owed::ChamferAlong`], as every held chamfer's does: its feet are read at
//! stations, and a turn of its rails between two of them is not seen.
//!
//! An edge the asks run on into across a seam's vertex ([`crate::insert::runs_on_across_seams`]) is
//! read where the run-on is, once the seams that end at a tangent end have been turned off it.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, SplitError};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_surface::blend::Blend;

use crate::chain::Chain;
use crate::error::TraceError;
use crate::law_split::Cut;
use crate::{BlendAsk, Chamfer, InsertError, Size};

/// `asks` on `body` with each chamfered edge cut where its chamfer starts to narrow into a
/// tangent end; `None` where none does.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`]; [`InsertError::Full`] and
/// [`InsertError::Finish`] for the draft.
// perf: PF1992: on a chamfer of distances only, a read of each edge's two ends; an edge with a
// tangent end is traced alone once more
pub(crate) fn cut(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Cut>, InsertError> {
    let mut at = Vec::new();
    // one budget for all the edges asked: an ask of many costs no more than one may
    let mut budget = cx.budget();
    for (i, ask) in asks.iter().enumerate() {
        let most = match ask.size {
            Size::Chamfer(Chamfer::Equal(d)) => d,
            Size::Chamfer(Chamfer::Distances { first, second, .. }) => first.max(second),
            _ => continue,
        };
        for (n, &e) in ask.edges.iter().enumerate() {
            let breaks = starts(body, ask, e, most.mm(), &mut budget, cx.stop)?;
            if !breaks.is_empty() {
                at.push((i, n, e, breaks));
            }
        }
    }
    cut_at(body, asks, at, cx)
}

/// An asked edge to cut: its ask, its place in the ask's list, itself, and the parameters.
pub(crate) type Places = (usize, usize, EdgeId, Vec<f64>);

/// `asks` on `body` with each edge of `at` (in the asks' order) cut at its places, a place that is
/// no point to cut at left out; `None` where nothing is cut.
///
/// # Errors
///
/// [`InsertError::Full`] and [`InsertError::Finish`] for the draft.
pub(crate) fn cut_at(
    body: &Brep,
    asks: &[BlendAsk],
    at: Vec<Places>,
    cx: &mut Cx<'_>,
) -> Result<Option<Cut>, InsertError> {
    if at.is_empty() {
        return Ok(None);
    }
    let mut draft = body.clone().into_draft();
    let mut out = asks.to_vec();
    let mut back = BTreeMap::new();
    // from the last edge back, so that a place in an ask's list stays that edge's
    for (i, n, e, mut breaks) in at.into_iter().rev() {
        // from the top of the parameter down: `e` keeps the bottom each time
        breaks.sort_by(|a, b| b.total_cmp(a));
        for t in breaks {
            let new = match draft.split_edge(e, t) {
                Ok((_, new)) => new,
                Err(SplitError::Full(_)) => return Err(InsertError::Full),
                // no point of the edge to cut it at: the blend keeps its crease in one face (module
                // docs)
                Err(_) => continue,
            };
            back.insert(new, e);
            if let Some(ask) = out.get_mut(i) {
                ask.edges.insert(n + 1, new);
            }
        }
    }
    if back.is_empty() {
        return Ok(None);
    }
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(crate::pole_fault::unfinished(cx.doc.resolution()))?;
    Ok(Some(Cut {
        body,
        changes,
        asks: out,
        back,
        mapped: false,
        not_mapped: Vec::new(),
    }))
}

/// Where on edge `e`, inside it, `ask`'s chamfer starts to narrow into an end by a
/// crease; nowhere for an edge that does not trace alone (module docs).
fn starts(
    body: &Brep,
    ask: &BlendAsk,
    e: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, InsertError> {
    let Ok((curve, [ta, tb])) = crate::chain::curve_of(body, e) else {
        return Ok(Vec::new());
    };
    let tolerance = body.resolution().approx();
    // nowhere, unless the cause is one that ends the operation
    let unless = |cause: TraceError| match cause {
        TraceError::Exhausted(x) => Err(InsertError::Exhausted(x)),
        TraceError::Stopped => Err(InsertError::Stopped),
        _ => Ok(Vec::new()),
    };
    let mut tangent = false;
    for t in [ta, tb] {
        match crate::trace::tangent_end(body, e, t, tolerance.mm() / size, budget, stop) {
            Ok(is) => tangent |= is,
            Err(cause) => return unless(cause),
        }
    }
    if !tangent {
        return Ok(Vec::new());
    }
    let traced = Chain::new(body, &[e]).and_then(|chain| {
        let (size, section) = (&ask.size, ask.section);
        // no farther than the edge's own ends: past a seam's vertex the curve can run on to
        // another tangent end, where no section stands (row PF7394)
        let to = [ta, tb];
        crate::trace::trace_to_ends(body, &chain, size, section, tolerance, to, budget, stop)
    });
    let traced = match traced {
        Ok(traced) => traced,
        Err(cause) => return unless(cause),
    };
    let on = |t: f64| -> Point3 { curve.point(t) };
    let zone = body.resolution().zone().mm();
    let clear = |t: f64| (on(t) - on(ta)).length() > zone && (on(t) - on(tb)).length() > zone;
    let middle = 0.5 * (ta + tb);
    let mut breaks = Vec::new();
    for r in traced.runs() {
        let blend = r.blend();
        let seeds = blend.supports().each_ref().map(|s| s.rail().point(middle));
        let from = [ta, tb].map(|end| {
            blend
                .narrows_from(middle, end, seeds, tolerance.mm())
                .filter(|&t| clear(t))
        });
        for (t, end) in from.into_iter().zip([ta, tb]) {
            // the stretch on either side of it: to the edge's end, and to the other place the
            // chamfer starts to narrow at or the other end
            let Some(t) = t else { continue };
            let other = if end == ta {
                from[1].unwrap_or(tb)
            } else {
                from[0].unwrap_or(ta)
            };
            let half = (end - middle).abs();
            if creased(blend, t, [end.min(other), end.max(other)], half) {
                breaks.push(t);
            }
        }
    }
    Ok(breaks)
}

/// The step along the edge a rail's direction is read over at either side of `t` ([`creased`]),
/// as a share of half the edge.
const STEP: f64 = 1e-3;

/// Whether a rail of `blend` turns at `t`, inside `over`, by more than [`PARALLEL_ANGLE_RAD`]:
/// its direction in space just before against just after, each over a step of `half` the edge's
/// [`STEP`] that starts one step off `t`, so that a rail fitted over the corner reads as one with
/// a joint there. Two steps on a side are no longer than `over` is there: past it is another
/// stretch, where the rail runs on past the edge or narrows into its other end.
fn creased(blend: &Blend, t: f64, over: [f64; 2], half: f64) -> bool {
    let [before, after] = steps(t, over, STEP * half);
    blend.supports().iter().any(|s| {
        let at = |t: f64| s.surface().point(s.rail().point(t));
        let a = at(t - before) - at(t - 2.0 * before);
        let b = at(t + 2.0 * after) - at(t + after);
        fmath::atan2(a.cross(b).length(), a.dot(b)) > PARALLEL_ANGLE_RAD
    })
}

/// The step before and after `t`: `step`, or half of what `over` has there where two do not fit.
fn steps(t: f64, over: [f64; 2], step: f64) -> [f64; 2] {
    [t - over[0], over[1] - t].map(|room| step.min(0.5 * room))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Review 1245B: narrowing that starts nearer than two steps to an end of its stretch is read
    /// inside the stretch, its other side as before.
    #[test]
    fn a_crease_is_read_inside_its_own_stretch() {
        assert_eq!(steps(4.0, [0.0, 10.0], 0.005), [0.005, 0.005]);
        let [before, after] = steps(9.996, [0.0, 10.0], 0.005);
        assert_eq!(before, 0.005);
        assert!((after - 0.002).abs() < 1e-12 && 9.996 + 2.0 * after <= 10.0);
        let [before, after] = steps(0.004, [0.0, 0.005], 0.005);
        assert!((before - 0.002).abs() < 1e-12 && (after - 0.0005).abs() < 1e-12);
    }
}
