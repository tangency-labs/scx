// Written for solidcorex. Apache-2.0.
//! Centring wide vertices (PT30; the pin's `centre_wide_vertices`, research 88): a vertex
//! whose recorded accuracy is at or past the ratio limit (09 §6) is moved to the middle of
//! its edges' ends and given the accuracy that move needs, where that is under the limit.
//!
//! **Items:** each vertex at or past the limit, in id order; one with fewer than two curve
//! ends at it (a lone vertex, or one edge's end) has nothing to centre on and is not an
//! item.
//!
//! **The move:** the ends are the curves' points at the vertex, enclosed. The centre is the
//! middle of their box; the spread is the box's diagonal. The gap left is the largest
//! certified distance from the centre to an end or to an end's lift on each face its edge
//! bounds (the pcurve at the same parameter, on the face's surface). The accuracy is the
//! largest of twice that gap, the spread, every edge's reach at the vertex and the zone
//! (the pin's `need` and its tolerance), recorded `Measured`. At or past the limit the move
//! does not fit ([`CentreCause::Limit`]).
//!
//! **Ends within** (the pin's `ends_within`): every end and every lift is certified within
//! the new reach and its edge's ([`CentreCause::EndOff`]). The pin then grows each edge's
//! tolerance to the spread; scx adds the two reaches wherever an end meets its vertex (09
//! §3), so no edge is written.
//!
//! **Put back:** the body with the move is finished on a copy of the draft; a move it
//! refuses ([`CentreCause::Finish`]) is never kept, and the input is never written, so the
//! pin's restore on failure and on cancel is by construction.

use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report, Skipped};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, UseGeom, VertexId};
use scx_num::cert::{Basis, Recorded};
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Bracket;

use crate::error::{CentreCause, RepairCause, RepairDefect, RepairError};
use crate::heal::OnItemFailure;

/// An edge's end at the vertex: the edge, its reach, and what must stay within reach of the
/// vertex (the curve's point, then each use's lift), enclosed.
struct End {
    edge: EdgeId,
    reach: f64,
    points: Vec<Point3<Ivl>>,
}

/// A planned move.
struct Move {
    centre: Point3,
    acc: Accuracy,
}

fn reach(r: Option<&Recorded>, zone: f64) -> f64 {
    r.map_or(zone, |r| r.acc.reveal_length().mm().max(zone))
}

fn mid(i: Ivl) -> f64 {
    0.5 * (i.lo + i.hi)
}

fn finite(p: Point3<Ivl>) -> bool {
    [p.x, p.y, p.z]
        .iter()
        .all(|c| c.lo.is_finite() && c.hi.is_finite())
}

/// The distance from `c` to `p`, enclosed.
fn distance(c: Point3, p: Point3<Ivl>) -> Ivl {
    let d = [
        p.x - Ivl::from(c.x),
        p.y - Ivl::from(c.y),
        p.z - Ivl::from(c.z),
    ];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// The ends at `v`; `None` when one cannot be enclosed.
fn ends_at(body: &Brep, v: VertexId) -> Option<Vec<End>> {
    let vx = body.vertex(v)?;
    let zone = body.resolution().zone().mm();
    let mut out = Vec::new();
    let mut seen = Vec::new();
    for e in vx.edges() {
        if seen.contains(&e.id()) {
            continue;
        }
        seen.push(e.id());
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let [s, t] = e.ends();
        for (end, at) in [(s, interval.min()), (t, interval.max())] {
            if end != v {
                continue;
            }
            let at = Ivl::from(at);
            let mut points = vec![curve.point_over(at)];
            for u in e.uses() {
                // A pcurve runs over the edge's own interval, whatever the use's sense.
                let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                    continue;
                };
                let uv = pc.point_over(at);
                let cell = Extent2d::from_corners(
                    Point2::new(uv.x.lo, uv.y.lo),
                    Point2::new(uv.x.hi, uv.y.hi),
                )?;
                let b = u.face().surface().box_over(cell)?;
                points.push(Point3::new(
                    Ivl::new(b.x_min(), b.x_max()),
                    Ivl::new(b.y_min(), b.y_max()),
                    Ivl::new(b.z_min(), b.z_max()),
                ));
            }
            if !points.iter().all(|&p| finite(p)) {
                return None;
            }
            out.push(End {
                edge: e.id(),
                reach: reach(e.accuracy(), zone),
                points,
            });
        }
    }
    Some(out)
}

/// The move of `v` (the pin's `centre_vertex`): `Ok(None)` when it has fewer than two
/// curve ends.
fn plan(body: &Brep, v: VertexId, limit: f64) -> Result<Option<Move>, CentreCause> {
    let not_finite = CentreCause::NotFinite { vertex: v };
    let ends = ends_at(body, v).ok_or_else(|| not_finite.clone())?;
    if ends.len() < 2 {
        return Ok(None);
    }
    let zone = body.resolution().zone().mm();
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for end in &ends {
        let Some(&p) = end.points.first() else {
            continue;
        };
        for (k, c) in [p.x, p.y, p.z].into_iter().enumerate() {
            let m = mid(c);
            if let (Some(l), Some(h)) = (lo.get_mut(k), hi.get_mut(k)) {
                *l = l.min(m);
                *h = h.max(m);
            }
        }
    }
    let centre = Point3::new(
        0.5 * (lo[0] + hi[0]),
        0.5 * (lo[1] + hi[1]),
        0.5 * (lo[2] + hi[2]),
    );
    let spread = hypot(hypot(hi[0] - lo[0], hi[1] - lo[1]), hi[2] - lo[2]);
    let mut gap = 0.0_f64;
    let mut widest = zone;
    for end in &ends {
        widest = widest.max(end.reach);
        for &p in &end.points {
            gap = gap.max(distance(centre, p).hi);
        }
    }
    let need = (2.0 * gap).max(spread).max(widest);
    if !(need.is_finite() && [centre.x, centre.y, centre.z].iter().all(|c| c.is_finite())) {
        return Err(not_finite);
    }
    if need >= limit {
        return Err(CentreCause::Limit {
            vertex: v,
            need: Length::from_mm(need),
            limit: Length::from_mm(limit),
        });
    }
    let acc = Accuracy::new(Length::from_mm(need)).ok_or_else(|| not_finite.clone())?;
    // The pin's `ends_within`: every end and lift within the two reaches, certified.
    for end in &ends {
        let allowed = need + end.reach;
        for &p in &end.points {
            let d = distance(centre, p);
            if d.hi > allowed {
                return Err(CentreCause::EndOff {
                    vertex: v,
                    edge: end.edge,
                    gap: Bracket::new(d.lo.max(0.0), d.hi).ok_or(not_finite)?,
                    allowed: Length::from_mm(allowed),
                });
            }
        }
    }
    Ok(Some(Move { centre, acc }))
}

/// Every wide vertex of `body` centred on its edges' ends (see the [module](self)).
///
/// # Errors
///
/// - [`RepairCause::OtherDocument`] for a body finished under another resolution;
/// - the first vertex's [`RepairCause::Centre`] under [`OnItemFailure::Stop`], every one
///   under [`OnItemFailure::Collect`] ([`RepairError::Items`]); under
///   [`OnItemFailure::Skip`] none;
/// - [`RepairError::Exhausted`] when the budget runs out (one unit per vertex asked),
///   [`RepairError::Cancelled`] when `cx.stop` is set;
/// - [`RepairError::Defect`] when the draft of kept moves does not finish: a bug.
pub fn centre_wide_vertices(
    body: &Brep,
    on_failure: OnItemFailure,
    cx: &mut Cx<'_>,
) -> Result<Done<CentreCause>, RepairError> {
    let res = cx.doc.resolution();
    if body.resolution() != res {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    cx.stop.check().map_err(|_| RepairError::Cancelled)?;
    let mut budget = cx.budget();
    let limit = res.zone().mm() * MAX_ACCURACY_RATIO;
    let items: Vec<VertexId> = body
        .vertices()
        .filter(|v| {
            v.accuracy()
                .is_some_and(|r| r.acc.reveal_length().mm() >= limit)
        })
        .map(scx_brep::Vertex::id)
        .collect();
    let mut d = body.edit();
    let mut moved = false;
    let mut failed: Vec<Skipped<CentreCause>> = Vec::new();
    for (item, &v) in items.iter().enumerate() {
        cx.stop.check().map_err(|_| RepairError::Cancelled)?;
        let work = budget.used();
        budget
            .charge(1)
            .map_err(|_| RepairError::Exhausted { item, work })?;
        let cause = match plan(body, v, limit) {
            Ok(None) => continue,
            Ok(Some(mv)) => {
                let mut trial = d.clone();
                if let Some(r) = trial.vertex_mut(v) {
                    r.point = mv.centre;
                    r.accuracy = Some(Arc::new(Recorded {
                        acc: mv.acc,
                        basis: Basis::Measured,
                    }));
                }
                match trial.clone().finish(cx.doc) {
                    Ok(_) => {
                        d = trial;
                        moved = true;
                        continue;
                    }
                    Err(u) => CentreCause::Finish {
                        vertex: v,
                        cause: Box::new(u.cause),
                    },
                }
            }
            Err(cause) => cause,
        };
        if on_failure == OnItemFailure::Stop {
            return Err(RepairError::Cause(RepairCause::Centre(cause)));
        }
        failed.push(Skipped {
            item,
            round: 1,
            cause,
        });
    }
    if on_failure == OnItemFailure::Collect && !failed.is_empty() {
        return Err(RepairError::Items(
            failed
                .into_iter()
                .map(|s| Skipped {
                    item: s.item,
                    round: s.round,
                    cause: RepairCause::Centre(s.cause),
                })
                .collect(),
        ));
    }
    let report = Report::new(Vec::new(), failed, Vec::new(), budget.used());
    if !moved {
        return Ok(Done::new(body.clone(), Changes::default(), report));
    }
    let (out, changes) = d
        .finish(cx.doc)
        .map_err(|u| RepairError::Defect(RepairDefect::Finish(Box::new(u.cause))))?;
    Ok(Done::new(out, changes, report))
}
