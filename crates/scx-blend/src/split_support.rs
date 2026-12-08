// Written for solidcorex. Apache-2.0.
//! The edge that splits a blend's support, one surface, into two faces, merged out on a copy
//! where the blend's contact lies past it (rows `PF899`, `PF996`, pin #15934).
//!
//! A cylinder joined to a plate is often two faces with a straight split between them, and the
//! face beside the rounded edge can be narrower than the ball reaches: the contact lies on the
//! same cylinder past the split. The pin decides this in closed form, in the section across the
//! edge's middle, before its trace, and rolls the ball on the face beyond
//! (`cylinder_rollover_supports`, #15767). Where the face beyond is on the same surface, the
//! merged face is the support the ball rolls on, and the blend on it is the pin's.
//!
//! **Decided before the blend ([`ahead`], row `PF996`).** For an asked straight edge between
//! two planes or cylinders (the pin's section: every rail is a line along the edge), where the
//! face beside it is a strip (one loop of the edge, the split, and an edge at each end), the
//! face beyond the split is on the same surface turned alike, and neither the split nor an end
//! edge to join is asked:
//!
//! - the ball's contact on that surface at the edge's middle is read as the trace reads its
//!   first station ([`crate::trace::contact`]);
//! - it must lie inside the face beyond, and the split must lie farther from the contact's
//!   line, all along, than the zone, the station's bound and the lines' own tolerances. Both
//!   are lines along the edge, so their least distance is in closed form.
//!
//! The blend then runs once, on a copy with the two faces merged and each end edge joined to
//! the one that carries it on. The rail lies past the split all along, so the split lies in
//! what the blend takes and is not put back. A contact within the zone of the split, short of
//! it, or past the face beyond takes the blend as it is (the round off its face, refused as
//! [`crate::Overflow::Off`] where nothing else builds it). Nothing is left of the strip, the
//! split or the strip's end edges, as in the pin's result.
//!
//! A free end where a support's split ends (row `PF937`) is not merged here: the round rolls on
//! over the split to the end (row `PF953`, [`crate::trace::roll_on`]).
//!
//! # Lineage
//!
//! The split is removed. The strip and the face beyond are told as merged, and so is each end
//! edge with the one it was joined to: the lower id holds what is left, which lies in the face
//! beyond ([`crate::own_splits`] tells its merges the same way).

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, FaceId, Fin, UvSide, VertexId};
use scx_num::budget::Budget;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::corner::BlendOptions;
use crate::flat::line_of;
use crate::insert::{blend_placed, reported};
use crate::plan::BlendAsk;
use crate::retried::Retried;
use crate::{Blended, InsertError, Size, TraceError};

/// An edge that splits one surface into two faces, and the faces merged across it.
pub(crate) struct Merged {
    pub(crate) body: Brep,
    pub(crate) changes: Changes,
    pub(crate) asks: Vec<BlendAsk>,
    /// The face the two became, in `body`.
    pub(crate) face: FaceId,
}

/// The face between a blend's edge and a split beside it: one loop of those two and an edge at
/// each end.
struct Strip {
    /// At each of the split's ends, the vertex and the strip's own edge there.
    ends: [(VertexId, EdgeId); 2],
}

/// [`Merged`] for `asks` on `body` where an asked edge's contact lies past a split of its
/// support (module docs), decided before any blend; `None` where none does, where an edge to
/// merge or join is asked for, or where the merge would take another edge with it. Owes
/// [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry) where a contact read took a refusal as
/// none ([`crate::trace::contact`], RD11), whatever the answer.
///
/// # Errors
///
/// A spent budget and a stop, from reading the contact.
pub(crate) fn ahead(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Retried<Option<Merged>>, InsertError> {
    let mut retried = None;
    let asked = |e: EdgeId| {
        asks.iter().any(|a| a.edges.contains(&e)) || opts.setbacks.iter().any(|s| s.edge == e)
    };
    for ask in asks {
        // a law's contact moves along the edge
        if matches!(ask.size, Size::Law(_)) {
            continue;
        }
        for &edge in &ask.edges {
            let Some(faces) = sides(body, edge) else {
                continue;
            };
            for face in faces {
                let Some((split, strip)) = beside(body, edge, face) else {
                    continue;
                };
                if asked(split.id()) {
                    continue;
                }
                let read = past(body, edge, face, &split, ask, budget, cx)?;
                retried = retried.or(read.retried);
                if !read.value {
                    continue;
                }
                let joins = strip.ends.map(|(v, _)| v);
                if let Some(on) = merged(body, asks, split.id(), &joins, asked, cx) {
                    return Ok(Retried {
                        value: Some(on),
                        retried,
                    });
                }
            }
        }
    }
    Ok(Retried {
        value: None,
        retried,
    })
}

/// The two faces of straight edge `edge` where each is a plane or a cylinder, the pin's
/// section ([`ahead`]); `None` otherwise.
fn sides(body: &Brep, edge: EdgeId) -> Option<[FaceId; 2]> {
    let e = body.edge(edge)?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    line_of(curve, *interval, fine(body))?;
    let fins: Vec<Fin> = e.fins().collect();
    let &[a, b] = fins.as_slice() else {
        return None;
    };
    let prismatic = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)))
    };
    (a.face != b.face && prismatic(a.face) && prismatic(b.face)).then_some([a.face, b.face])
}

/// The tolerance a line is read within: a net within a thousandth of the body's zone of one.
fn fine(body: &Brep) -> f64 {
    1e-3 * body.resolution().zone().mm()
}

/// Whether the ball of `ask` on `edge` touches the surface of `face` inside the face beyond
/// `split`, with the split farther from the contact's line than the zone, the contact's
/// bound and the two lines' tolerances (module docs).
#[allow(clippy::too_many_arguments)]
fn past(
    body: &Brep,
    edge: EdgeId,
    face: FaceId,
    split: &Edge<'_>,
    ask: &BlendAsk,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Retried<bool>, InsertError> {
    let tolerance = cx.doc.resolution().approx();
    let read = crate::trace::contact(
        body,
        edge,
        &ask.size,
        ask.section,
        tolerance,
        budget,
        cx.stop,
    );
    let (contact, retried) = match read {
        Ok(Retried {
            value: Some(c),
            retried,
        }) => (c, retried),
        Ok(Retried { retried, .. }) => {
            return Ok(Retried {
                value: false,
                retried,
            });
        }
        Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(_) => return Err(InsertError::Stopped),
    };
    let no = Retried {
        value: false,
        retried,
    };
    let station = contact.station;
    let Some(k) = contact.faces.iter().position(|f| *f == face) else {
        return Ok(no);
    };
    let (Some(&uv), Some(&foot)) = (station.uv().get(k), station.feet().get(k)) else {
        return Ok(no);
    };
    let Some(beyond) = split.fins().map(|f| f.face).find(|f| *f != face) else {
        return Ok(no);
    };
    let Some(beyond) = body.face(beyond) else {
        return Ok(no);
    };
    if crate::trace::side_on(beyond, uv, None).ok() != Some(UvSide::Inside) {
        return Ok(no);
    }
    let fine = fine(body);
    let along = |e: &Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => line_of(curve, *interval, fine)
            .map(|l| (l, curve.point(interval.min()), curve.point(interval.max()))),
        EdgeShape::Collapsed => None,
    };
    let (Some(((_, d), _, _)), Some((_, a, b))) =
        (body.edge(edge).and_then(|e| along(&e)), along(split))
    else {
        return Ok(no);
    };
    let off = |p: Point3| {
        let w = p - foot;
        w - d * w.dot(d)
    };
    // the offset from the contact's line changes linearly along the split
    let (a, b) = (off(a), off(b));
    let span = b - a;
    let dd = span.dot(span);
    let t = if dd > 0.0 {
        (-a.dot(span) / dd).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let zone = body.resolution().zone().mm();
    Ok(Retried {
        value: (a + span * t).length() > zone + station.bound() + 2.0 * fine,
        retried,
    })
}

/// The copy of `body` with the faces across `split` merged and the two edges left at each of
/// `joins` joined (a strip's end edges joined to those that carry them on), and `asks` on it;
/// `None` where an edge to join is asked for, is not carried on by one edge on its own curve,
/// or the merge would take another edge with it.
pub(crate) fn merged(
    body: &Brep,
    asks: &[BlendAsk],
    split: EdgeId,
    joins: &[VertexId],
    asked: impl Fn(EdgeId) -> bool,
    cx: &Cx<'_>,
) -> Option<Merged> {
    let mut draft = body.edit();
    let made = draft
        .merge_faces_across(split, &std::collections::BTreeSet::new(), cx.doc)
        .ok()?;
    if made.removed != [split] {
        return None;
    }
    for &v in joins {
        let made = draft.join_edges_at_anew(v, cx.doc).ok()?;
        if asked(made.absorbed) || asked(made.survivor) {
            return None;
        }
    }
    let (body, changes) = draft.finish(cx.doc).ok()?;
    let kept = |f: FaceId| {
        if f == made.absorbed { made.survivor } else { f }
    };
    let asks = asks
        .iter()
        .map(|a| BlendAsk {
            edges: a.edges.clone(),
            size: match &a.size {
                Size::Chamfer(c) => Size::Chamfer(c.with_along(kept)),
                size => size.clone(),
            },
            section: a.section,
        })
        .collect();
    Some(Merged {
        body,
        changes,
        asks,
        face: made.survivor,
    })
}

/// The edge beside `link` that splits the surface of `face`, and `face` as the strip between
/// the two; `None` where it is not one.
fn beside(body: &Brep, link: EdgeId, face: FaceId) -> Option<(Edge<'_>, Strip)> {
    let strip = body.face(face)?;
    let uses: Vec<EdgeId> = strip.uses().map(|u| u.record().edge).collect();
    if strip.loops().len() != 1 || uses.len() != 4 || !uses.contains(&link) {
        return None;
    }
    let near = body.edge(link)?.ends();
    let far = uses.iter().copied().find(|&e| {
        e != link
            && body
                .edge(e)
                .is_some_and(|e| !e.ends().iter().any(|v| near.contains(v)))
    })?;
    let ends = body.edge(far)?.ends();
    let split = splits_at(body, ends[0]).find(|e| e.id() == far)?;
    let own = |v: VertexId| {
        uses.iter()
            .copied()
            .find(|&e| e != far && body.edge(e).is_some_and(|e| e.ends().contains(&v)))
            .map(|e| (v, e))
    };
    let ends = [own(ends[0])?, own(ends[1])?];
    Some((split, Strip { ends }))
}

/// The edges that end at `v` between two faces of one surface that run opposite ways along
/// them, in order.
pub(crate) fn splits_at(body: &Brep, v: VertexId) -> impl Iterator<Item = Edge<'_>> {
    body.vertex(v)
        .into_iter()
        .flat_map(scx_brep::Vertex::edges)
        .filter_map(|e| {
            let fins: Vec<Fin> = e.fins().collect();
            let &[a, b] = fins.as_slice() else {
                return None;
            };
            let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
            (a.face != b.face && a.sense != b.sense && surface(a.face)? == surface(b.face)?)
                .then_some(e)
        })
}

/// The merged body blended as asked, its changes told from `body`'s, `budget` charged.
///
/// # Errors
///
/// The blend's own, a spent budget and a stop.
pub(crate) fn blend_merged(
    on: Merged,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let Blended {
        done,
        made,
        fills,
        removed,
    } = cx.metered(budget, |cx| blend_placed(&on.body, &on.asks, opts, cx))?;
    let report = reported(&done.body, budget.used());
    let changes = on.changes.then(done.changes, &done.body, |o| o);
    Ok(Blended {
        removed,
        ..Blended::new(Done::new(done.body, changes, report), made, fills)
    })
}
