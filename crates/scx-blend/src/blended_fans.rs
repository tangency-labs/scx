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

use scx_brep::op::{Cx, Report};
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
    // what the joins say: a vertex kept by one may reach further than it did
    let mut said = Report::empty(0);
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
            said.extend(joined.report.kind());
            changes = changes.then(joined.changes, &joined.body, |o| o);
            body = joined.body;
        }
    }
    let report = crate::insert::reported(&body, done.report.work).then(said);
    Ok(Blended::new(
        scx_brep::op::Done::new(body, changes, report),
        made,
        corners,
    ))
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_brep::op::{Done, PlainCx, WarningKind};
    use scx_brep::{Document, Entity, compound};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_testkit::bodies::made;

    use super::*;

    /// Two unit blocks 0.016 apart, a corner of the second moved half way to the first's and
    /// said to reach its edges: joined there after a blend, the corner kept reaches further than
    /// it did. That, and the work it took, is in the blend's report.
    #[test]
    fn what_a_join_raises_is_in_the_blends_report() {
        let doc = Document::default();
        let cube = |x: f64, y: f64| {
            let (z, x_axis) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
            let at = Frame::new(Point3::new(x, y, y), z, x_axis).unwrap();
            made::block(&at, [Length::from_mm(1.0); 3], &doc)
                .unwrap()
                .body
        };
        let body = compound(&[&cube(0.0, 0.0), &cube(1.016, 1.0)], &doc)
            .unwrap()
            .0;
        let corner = |x: f64| {
            let p = Point3::new(x, 1.0, 1.0);
            let mut near = body.vertices().filter(|v| v.point().distance(p) < 1e-9);
            near.next().unwrap().id()
        };
        let (kept, moved) = (corner(1.0), corner(1.016));
        let mut draft = body.edit();
        let v = draft.vertex_mut(moved).unwrap();
        v.point = Point3::new(1.008, 1.0, 1.0);
        v.accuracy = Recorded::measured(Length::from_mm(0.01)).map(Arc::new);
        let body = draft.finish(&doc).unwrap().0;

        let done = Done::new(body, Changes::default(), Report::empty(7));
        let blended = Blended::new(done, Vec::new(), Vec::new());
        let mut own = PlainCx::new();
        let at = [Point3::new(1.0, 1.0, 1.0)];
        let out = join(Changes::default(), &at, blended, &mut own.cx(&doc)).unwrap();
        assert_eq!(out.done.body.vertices().count(), 15);
        let report = &out.done.report;
        let raised: Vec<Entity> = report.raised.iter().map(|r| r.entity).collect();
        assert_eq!(raised, [Entity::Vertex(kept)]);
        let said = |w: &&scx_brep::op::Warning| w.kind == WarningKind::AccuracyRaised;
        assert_eq!(report.warnings.iter().filter(said).count(), 1);
        assert!(own.charged() > 0);
        assert_eq!(report.work, 7 + own.charged());
    }
}
