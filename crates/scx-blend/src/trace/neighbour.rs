// Written for solidcorex. Apache-2.0.

//! A link traced on a neighbour's support (row `BL16u`): where one face of the edge meets
//! another face along a smooth (G1) seam and the ball never touches the first, its foot lies
//! on the neighbour the whole length of the link. The run is the ball rolling on the
//! neighbour's support and the edge's other face, on the edge's own spine.
//!
//! The pin's order of work (`Recovery`, the roll-over of a spring curve past a smooth edge)
//! swaps the support across the seam where a traced rail crosses it. A link whose first
//! station is already past the seam has no crossing to swap at, so the swap is made before
//! the march: each smooth neighbour of the face whose foot is off, in the face's loop order,
//! is tried as that slot's support, and the first whose first station has both feet on their
//! faces is marched. The march certifies the run as any other (both rails on their faces,
//! each span proved); a neighbour that does not start on its face, or a march that fails,
//! leaves the link off its face as before ([`TraceError::StartsOutside`]).

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::{Blend, Section, Side, Size as DefSize, Support};

use super::{Run, Tracer, Whole, first_station, march_run, placeholder};
use crate::TraceError;
use crate::chain::{Reading, read};

/// The faces across the smooth seams of `face`, other than `edge`'s and `other`, each with
/// the seam edge, in the face's loop order and once each.
pub(super) fn smooth_neighbours(
    tracer: &Tracer<'_>,
    face: FaceId,
    other: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(EdgeId, FaceId)>, TraceError> {
    let body = tracer.body;
    let Some(f) = body.face(face) else {
        return Ok(Vec::new());
    };
    let mut out: Vec<(EdgeId, FaceId)> = Vec::new();
    for lp in f.loops() {
        for u in lp.uses() {
            let x = u.record().edge;
            if x == tracer.edge || out.iter().any(|(e, _)| *e == x) {
                continue;
            }
            let Some(edge) = body.edge(x) else {
                continue;
            };
            let Some(n) = edge.fins().map(|fin| fin.face).find(|g| *g != face) else {
                continue;
            };
            if n == other || out.iter().any(|(_, g)| *g == n) {
                continue;
            }
            match crate::sides(body, x, tracer.scale, budget, stop) {
                Err(TraceError::Smooth { .. }) => out.push((x, n)),
                Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                _ => {}
            }
        }
    }
    Ok(out)
}

/// The smooth seams between `face` and `onto`, `known` (one of them) first: a hole or a notch
/// through the joint of two faces cuts it into several edges.
pub(super) fn smooth_seams(
    tracer: &Tracer<'_>,
    [face, onto]: [FaceId; 2],
    known: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EdgeId>, TraceError> {
    let body = tracer.body;
    let mut out = vec![known];
    for lp in body.face(face).into_iter().flat_map(scx_brep::Face::loops) {
        for u in lp.uses() {
            let x = u.record().edge;
            let joins = |e: scx_brep::Edge<'_>| e.fins().any(|fin| fin.face == onto);
            if x == tracer.edge || out.contains(&x) || !body.edge(x).is_some_and(joins) {
                continue;
            }
            match crate::sides(body, x, tracer.scale, budget, stop) {
                Err(TraceError::Smooth { .. }) => out.push(x),
                Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                _ => {}
            }
        }
    }
    Ok(out)
}

/// The side of `onto`'s support across the smooth seam `seam` from `face`, whose support
/// is on `side`: the same where the two surfaces' natural normals agree there, else the
/// other. `None` where the seam cannot be read.
pub(super) fn side_across(
    body: &Brep,
    seam: EdgeId,
    face: FaceId,
    onto: FaceId,
    side: Side,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Side>, TraceError> {
    let Ok((_, [a, b])) = crate::chain::curve_of(body, seam) else {
        return Ok(None);
    };
    let r = match read(body, seam, 0.5 * (a + b), budget, stop) {
        Ok(r) => r,
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
        Err(_) => return Ok(None),
    };
    let at = |f: FaceId| r.faces.iter().position(|g| *g == f);
    let (Some(i), Some(j)) = (at(face), at(onto)) else {
        return Ok(None);
    };
    let (Some(ni), Some(nj)) = (r.n.get(i), r.n.get(j)) else {
        return Ok(None);
    };
    let agree = ni.dot(*nj);
    Ok(if !agree.is_finite() || agree == 0.0 {
        None
    } else if agree > 0.0 {
        Some(side)
    } else {
        Some(match side {
            Side::Front => Side::Back,
            Side::Back => Side::Front,
        })
    })
}

/// What the edge's own march was started from, for its retry on a neighbour.
pub(super) struct Start<'r> {
    pub(super) reading: &'r Reading,
    pub(super) tm: f64,
    pub(super) seeds: [Point2; 2],
    /// Each slot's seed point in space, before it was found on its face.
    pub(super) near: [Point3; 2],
    pub(super) lims: [f64; 2],
    pub(super) reach: f64,
    pub(super) joins: [Option<scx_brep::VertexId>; 2],
    pub(super) size: DefSize,
    pub(super) section: Section,
}

/// The run of `tracer`'s edge with slot `k`'s support swapped for a smooth neighbour's
/// (the module docs); `None` where no neighbour starts on its face and marches.
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn on_neighbour(
    tracer: &Tracer<'_>,
    start: &Start<'_>,
    k: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, TraceError> {
    let body = tracer.body;
    let (Some(&face), Some(&other)) = (tracer.faces.get(k), tracer.faces.get(1 - k)) else {
        return Ok(None);
    };
    let Some(own) = tracer.blend.supports().get(k).map(Support::side) else {
        return Ok(None);
    };
    for (seam, n) in smooth_neighbours(tracer, face, other, budget, stop)? {
        let Some(side) = side_across(body, seam, face, n, own, budget, stop)? else {
            continue;
        };
        let Some(nf) = body.face(n) else {
            continue;
        };
        if !nf.is_region_proved() {
            continue;
        }
        let near = start.near.get(k).copied().unwrap_or(start.reading.p);
        budget.charge(1)?;
        let seed = match nf.surface().invert(near, None, None, budget, stop) {
            Ok(inv) => inv.foot().at,
            Err(_) => continue,
        };
        let mut seeds = start.seeds;
        let mut faces = tracer.faces;
        if let (Some(s), Some(f)) = (seeds.get_mut(k), faces.get_mut(k)) {
            *s = seed;
            *f = n;
        }
        let [a, b] = tracer.blend.supports();
        let swapped = Support::new(Arc::new(nf.surface().clone()), side, placeholder(seed)?);
        let pair = if k == 0 {
            [swapped, b.clone()]
        } else {
            [a.clone(), swapped]
        };
        let Ok(blend) = Blend::new(
            pair,
            tracer.blend.spine().clone(),
            start.size.clone(),
            start.section,
        ) else {
            continue;
        };
        let t = Tracer {
            sides: super::Sides::default(),
            inward: [scx_num::vector2d::Vec2::default(); 2],
            body,
            edge: tracer.edge,
            faces,
            blend,
            edge_t: tracer.edge_t,
            tol: tracer.tol,
            scale: tracer.scale,
            entry: tracer.entry,
            vanish: tracer.vanish,
            zeros: tracer.zeros,
            runs_out: [false; 2],
            settles: false,
            // the swapped rail is on its face; the other keeps its continued support
            past: {
                let mut past = tracer.past;
                if let Some(p) = past.get_mut(k) {
                    *p = false;
                }
                past
            },
            unrolled: tracer.unrolled,
            swapped: tracer.swapped,
            // the swapped slot is the neighbour's surface
            ruled: {
                let mut r = tracer.ruled;
                if let Some(x) = r.get_mut(k) {
                    *x = false;
                }
                r
            },
            continued: {
                let mut r = tracer.continued;
                if let Some(x) = r.get_mut(k) {
                    *x = false;
                }
                r
            },
            sampled: tracer.sampled,
            exits: tracer.exits,
            exit_past_end: None,
            proofs: tracer.proofs,
            creased: tracer.creased,
        };
        let reading = Reading {
            faces,
            ..*start.reading
        };
        let marched = first_station(
            &t,
            &reading,
            start.tm,
            seeds,
            None,
            &start.size,
            budget,
            stop,
        )
        .and_then(|first| {
            march_run::<Whole>(
                &t,
                &reading,
                start.tm,
                first,
                seeds,
                [start.lims, [start.reach, 0.0]],
                (start.joins, [false; 2]),
                start.size.clone(),
                start.section,
                budget,
                stop,
            )
        });
        match marched {
            Ok(run) => return Ok(Some(run)),
            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
            Err(_) => {}
        }
    }
    Ok(None)
}
