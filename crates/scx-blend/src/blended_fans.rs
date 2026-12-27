// Written for solidcorex. Apache-2.0.
//! A blended edge's end vertex where the body touches itself, split into one vertex per fan
//! of faces before the blend and joined again after it (row `PF1564`; the pin's
//! `parameters_split_blended_vertex_fans` and `join_blended_vertex_fans`, the fork's
//! `SmFilletExecutive::SplitBlendedVertexFans` / `JoinBlendedVertexFans`, WR-665).
//!
//! **Split.** Each asked edge's two end vertices, once each and not one made here, are split
//! by their fans ([`scx_local::split_vertex_fans`]). A vertex with one fan is left as it is.
//! So each fan's corner is planned on its own: on two cubes' worth of material that touch
//! along one point (the pin's `issue_2088` up-down squares), an edge of one fan ends square on
//! that fan's faces and does not meet the other fan's.
//!
//! **Join.** After the blend, the vertices of the result still at a split point (within their
//! own reach of it: the zone, or a recorded accuracy past it) are joined into the first of
//! them ([`scx_local::join_vertex_fans`]). Where the blend took the point away, none is left.
//!
//! The split and the join change no geometry. Their changes are composed with the blend's,
//! so the result's changes are told from the body as given.
//!
//! **Differences from the pin.** A vertex is split only where its edges, joined through the
//! faces they share, fall into two groups or more. A face that touches itself at the vertex
//! (its loop passing it in two fans) joins them into one group, and that vertex is left as
//! it is; the pin's split cuts it.
//!
//! **Seam run-ons.** As the pin, the edges that continue an asked edge across a seam's vertex
//! (`parameters_runs_on_across_seams`, added to the edge list before the split; scx's
//! `insert::runs_on_across_seams`) have their ends split too, so a run-on's far end where the
//! body touches itself is split as an asked edge's is.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, FaceId, VertexId};
use scx_num::cert::Recorded;
use scx_num::vector3d::Point3;

use crate::plan::BlendAsk;
use crate::{Blended, InsertError};

/// The body with its asked edges' ends split by their fans, what that changed, and the
/// points split.
pub(crate) struct Split {
    /// The body split.
    pub body: Brep,
    /// What the split changed.
    pub changes: Changes,
    /// The point of each vertex split, in order.
    pub points: Vec<Point3>,
}

/// [`Split`] of `body` for `asks`: `None` where no end vertex has more than one fan (module
/// docs).
///
/// # Errors
///
/// [`InsertError::Fans`] where a split is refused or unsupported.
pub(crate) fn split(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Split>, InsertError> {
    let mut done: BTreeSet<VertexId> = BTreeSet::new();
    let mut out: Option<Split> = None;
    // (#2864) the edges an asked edge runs on into across a seam's vertex, whose far ends
    // the pin splits too: it adds them to the edge list before its split
    // perf: the seam walk runs here and again before the plan (SD46's walk, topology, knot
    // reads and one tangent test per end of each asked edge)
    let ran = crate::insert::runs_on_across_seams(body, asks)?;
    let asks = ran.as_deref().unwrap_or(asks);
    for &e in asks.iter().flat_map(|a| &a.edges) {
        let ends = match body.edge(e) {
            Some(edge) => edge.geometry().ends,
            // an edge not in the body: the plan refuses it by name
            None => continue,
        };
        for v in ends {
            if !done.insert(v) {
                continue;
            }
            let on = out.as_ref().map_or(body, |s| &s.body);
            // one fan (or a wire edge, or fans sharing an edge): nothing to split, read
            // before the split's draft is made
            if !may_split(on, v) {
                continue;
            }
            let split = scx_local::split_vertex_fans(on, v, cx)
                .map_err(|cause| InsertError::Fans { vertex: v, cause })?;
            if split.made.is_empty() {
                continue;
            }
            let point = on.vertex(v).map(scx_brep::Vertex::point);
            done.extend(split.made.iter().copied());
            let scx_local::FansSplit { done: d, .. } = split;
            out = Some(match out.take() {
                None => Split {
                    body: d.body,
                    changes: d.changes,
                    points: Vec::new(),
                },
                Some(s) => Split {
                    changes: s.changes.then(d.changes, &d.body, |o| o),
                    body: d.body,
                    points: s.points,
                },
            });
            if let (Some(s), Some(p)) = (out.as_mut(), point) {
                s.points.push(p);
            }
        }
    }
    Ok(out)
}

/// Whether `v` has more than one fan, read without a draft: its edges, joined where they
/// bound one face, are not all one group. Edges of one fan are joined through the face
/// corners between them, so two groups are two fans. A face that touches itself at the vertex
/// joins its fans into one group here, and is not split (module docs).
fn may_split(body: &Brep, v: VertexId) -> bool {
    let Some(vertex) = body.vertex(v) else {
        return false;
    };
    let mut faces: Vec<BTreeSet<FaceId>> = Vec::new();
    for e in vertex.edges() {
        let fs: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
        if fs.is_empty() {
            // a wire edge: the split leaves the vertex
            return false;
        }
        faces.push(fs);
    }
    // the edges reached from the first through the faces they share; one left over is
    // another fan's
    let Some((first, mut rest)) = faces.split_first().map(|(f, r)| (f.clone(), r.to_vec())) else {
        return false;
    };
    let mut reached = first;
    loop {
        let before = rest.len();
        rest.retain(|fs| {
            if reached.is_disjoint(fs) {
                return true;
            }
            reached.extend(fs.iter().copied());
            false
        });
        if rest.is_empty() {
            return false;
        }
        if rest.len() == before {
            return true;
        }
    }
}

/// `blended`, its vertices still at one of `points` joined into the first of them there
/// (module docs), its changes composed after `split`'s.
///
/// # Errors
///
/// [`InsertError::Fans`] where a join is refused.
pub(crate) fn join(
    split: Changes,
    points: &[Point3],
    blended: Blended,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let Blended {
        done,
        made,
        corners,
        ends: _,
    } = blended;
    let corners = crate::made_corner::traced(corners, &split);
    let mut body = done.body;
    let mut changes = split.then(done.changes, &body, |o| o);
    let zone = body.resolution().zone().mm();
    let reach = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.length().mm().max(zone));
    for &at in points {
        let near: Vec<VertexId> = body
            .vertices()
            .filter(|v| v.point().distance(at) <= reach(v.accuracy()))
            .map(scx_brep::Vertex::id)
            .collect();
        let Some((&survivor, rest)) = near.split_first() else {
            continue;
        };
        for &other in rest {
            let joined =
                scx_local::join_vertex_fans(&body, survivor, other, cx).map_err(|cause| {
                    InsertError::Fans {
                        vertex: other,
                        cause,
                    }
                })?;
            changes = changes.then(joined.changes, &joined.body, |o| o);
            body = joined.body;
        }
    }
    let report = crate::insert::reported(&body, done.report.work);
    Ok(Blended::new(
        scx_brep::op::Done::new(body, changes, report),
        made,
        corners,
    ))
}
