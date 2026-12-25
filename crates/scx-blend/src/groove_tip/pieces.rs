// Written for solidcorex. Apache-2.0.
//! A ring held as pieces of one net (row `PF9081`): a ring's face cut in two and then written on
//! nets has a net a piece, none of which closes, so option F did not see a ring and the chamfer
//! went to the blend, which builds another body (docs/12
//! `pin-groove-rim-chamfer-short-of-option-f`).
//!
//! The cut line is an edge between two faces of one surface, so the pieces are put back on that
//! surface before the plan is read ([`whole`]), as a cut torus's faces are on their torus, and
//! each face of the result is put on its own piece again ([`back`]). No edge moves: the joined
//! net is each piece over that piece's domain, on the same parameters to their rounding.
//!
//! Two nets are pieces of one where the one is proved to run on from the other by their control
//! points and knots ([`NurbsSurface::run_on`]), and they are a ring where the net they make closes
//! both ways ([`rings`]); never because both look like one torus. Any others stay as they are.

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_bodyq::{BodyqError, JoinTolerances, join};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Exhausted};
use scx_num::extent2d::Extent2d;
use scx_num::math::EFF_ZERO;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::host::{rings, wall_planes};
use super::{faces_of, groove_on};
use crate::insert::{Blended, InsertError};
use crate::touching_faces::TANGENT;

/// A body whose ring is on one net, and what that net was put together from.
pub(super) struct Whole {
    pub(super) body: Brep,
    net: Surface,
    pieces: Vec<(Extent2d, Surface)>,
}

/// `body` with the pieces of the ring `edges` lie on all on the net they are pieces of; `None`
/// where a face there is a ring as it is, or its net and those of the faces around it do not
/// make one.
// perf: a walk over the faces beside the asked edges; a net joined a piece where they are nets
// that do not close
pub(super) fn whole(body: &Brep, edges: &[EdgeId], cx: &Cx<'_>) -> Option<Whole> {
    let net_of = |f: FaceId| match body.face(f)?.surface() {
        Surface::Nurbs(n) => Some(n.clone()),
        _ => None,
    };
    let beside: BTreeSet<FaceId> = edges.iter().flat_map(|&e| faces_of(body, e)).collect();
    beside.iter().find_map(|&seed| {
        let first = net_of(seed)?;
        if rings(&Surface::Nurbs(first.clone())) {
            return None;
        }
        let mut net = NurbsSurface::clone(&first);
        let mut faces = BTreeSet::from([seed]);
        let mut pieces = vec![(net.domain(), Surface::Nurbs(first))];
        // the faces round those taken, each once a net that runs on from what is joined so far
        'more: loop {
            for f in around(body, &faces) {
                let Some(next) = net_of(f) else { continue };
                if pieces
                    .iter()
                    .any(|(_, s)| *s == Surface::Nurbs(next.clone()))
                {
                    faces.insert(f);
                    continue 'more;
                }
                if let Some(joined) = run_on(&net, &next) {
                    net = joined;
                    faces.insert(f);
                    pieces.push((next.domain(), Surface::Nurbs(next)));
                    continue 'more;
                }
            }
            break;
        }
        if pieces.len() < 2 {
            return None;
        }
        let net = Surface::Nurbs(Arc::new(net).with_smooth_periods());
        if !rings(&net) {
            return None;
        }
        let mut draft = body.edit();
        for &f in &faces {
            draft.edit_face(f, |r| r.surface = net.clone())?;
        }
        let (body, _) = draft.finish(cx.doc).ok()?;
        Some(Whole { body, net, pieces })
    })
}

/// Where a closing groove is cut in a face that closes round it and runs on smoothly into others,
/// on nets not shown to be one ([`whole`] is asked first): the groove's first tip. `None` for any
/// other edges.
///
/// # Errors
///
/// The budget's or a stop's, from the reading of an edge.
// perf: topology and closures only, but where a groove's face on a net closes one way: the edges
// round it, and round those it runs on into, read for a crease each
pub(super) fn parted(
    body: &Brep,
    edges: &[EdgeId],
    cx: &Cx<'_>,
) -> Result<Option<VertexId>, InsertError> {
    let Some(&first) = edges.first() else {
        return Ok(None);
    };
    let round = |f: FaceId| match body.face(f).map(scx_brep::Face::surface) {
        Some(s @ Surface::Nurbs(n)) => {
            !rings(s)
                && [ParamAxis::U, ParamAxis::V]
                    .into_iter()
                    .any(|a| n.closes(a))
        }
        _ => false,
    };
    let mut budget = cx.budget();
    for seed in faces_of(body, first).into_iter().filter(|&f| round(f)) {
        let mut faces = BTreeSet::from([seed]);
        let mut read = BTreeSet::new();
        while let Some(e) = beside(body, &faces)
            .into_iter()
            .find(|e| !edges.contains(e) && !read.contains(e))
        {
            read.insert(e);
            let on = faces_of(body, e);
            if on.iter().any(|f| !faces.contains(f)) && smooth(body, e, &mut budget, cx)? {
                faces.extend(on);
            }
        }
        let own = body.face(seed).map(scx_brep::Face::surface);
        if faces
            .iter()
            .all(|&f| body.face(f).map(scx_brep::Face::surface) == own)
        {
            continue;
        }
        let groove = groove_on(body, edges, seed, &|f| faces.contains(&f));
        let zone = body.resolution().zone().mm();
        if let Some(g) = groove.filter(|g| wall_planes(body, g, zone).is_some()) {
            return Ok(Some(g.tips[0]));
        }
    }
    Ok(None)
}

/// Whether the faces across `e` are not shown to make a crease there.
fn smooth(body: &Brep, e: EdgeId, budget: &mut Budget, cx: &Cx<'_>) -> Result<bool, InsertError> {
    let within = JoinTolerances {
        gap: body.resolution().zone(),
        angle: TANGENT,
        // no bound on the curvature is asked
        curvature: 1.0 / body.resolution().zone().mm(),
    };
    match join(body, e, &within, budget, cx.stop) {
        Ok(j) => Ok(!j.crease(TANGENT)),
        Err(BodyqError::Exhausted { limit }) => Err(InsertError::Exhausted(Exhausted { limit })),
        Err(BodyqError::Cancelled) => Err(InsertError::Stopped),
        // (an edge that is not read is no proof of a crease)
        Err(_) => Ok(true),
    }
}

/// The edges of `faces`.
fn beside(body: &Brep, faces: &BTreeSet<FaceId>) -> BTreeSet<EdgeId> {
    faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(scx_brep::Face::loops)
        .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .collect()
}

/// The faces across an edge from one of `faces` and not among them.
fn around(body: &Brep, faces: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    beside(body, faces)
        .into_iter()
        .flat_map(|e| faces_of(body, e))
        .filter(|f| !faces.contains(f))
        .collect()
}

/// The net `a` and `b` are the two pieces of; `None` where neither runs on from the other.
fn run_on(a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> Option<NurbsSurface<3>> {
    [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .find_map(|axis| a.run_on(b, axis).or_else(|| b.run_on(a, axis)))
}

impl Whole {
    /// `blended`, made on the whole ring, with each face on it back on the piece whose domain holds
    /// it. One that runs over more than one piece stays on the whole net, which is the same surface
    /// there. Ids, edges and warnings are as they were.
    pub(super) fn back(self, mut blended: Blended, cx: &Cx<'_>) -> Blended {
        let on_piece = |f: scx_brep::Face<'_>| {
            let over = f.uv_box().filter(|_| *f.surface() == self.net)?;
            let holds = |d: &Extent2d, s: &Surface| {
                // (a piece that repeats one way has the face wherever it runs that way)
                let round = |a| matches!(s, Surface::Nurbs(n) if n.period(a).is_some());
                let (lo, hi, a, b) = (d.min(), d.max(), over.min(), over.max());
                // (the join moves a piece's parameters by the rounding it allows between two)
                let within = |lo: f64, hi: f64, a: f64, b: f64| {
                    let hair = EFF_ZERO * lo.abs().max(hi.abs());
                    lo - hair <= a && b <= hi + hair
                };
                (round(ParamAxis::U) || within(lo.x, hi.x, a.x, b.x))
                    && (round(ParamAxis::V) || within(lo.y, hi.y, a.y, b.y))
            };
            // the piece as it is, or saying that it repeats where the face now runs past its cut
            let as_is = self.pieces.iter().find(|(d, s)| holds(d, s));
            let piece = as_is.map(|(_, s)| s.clone()).or_else(|| {
                self.pieces.iter().find_map(|(d, s)| {
                    let Surface::Nurbs(n) = s else { return None };
                    let s = Surface::Nurbs(n.clone().with_smooth_periods());
                    holds(d, &s).then_some(s)
                })
            })?;
            Some((f.id(), piece))
        };
        let swaps: Vec<_> = blended.done.body.faces().filter_map(on_piece).collect();
        let mut draft = blended.done.body.edit();
        for (f, piece) in swaps {
            draft.edit_face(f, |r| r.surface = piece);
        }
        // (a body whose faces do not go back is still the chamfer, on the whole net)
        let Ok((body, changes)) = draft.finish_sides_carried(cx.doc, &[&blended.done.body]) else {
            return blended;
        };
        let warnings = core::mem::take(&mut blended.done.report.warnings);
        let report = Report::new(warnings, Vec::new(), Vec::new(), 0);
        blended.done = blended.done.then(Done::new(body, changes, report));
        blended
    }
}
