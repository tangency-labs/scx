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
//! **Strips in a row (row `PF2351`).** Where the face beyond is itself a strip of the same
//! surface (two or three splits inside the band), the walk goes on across its far split, and
//! the next, to the face the contact lies inside; every split it crosses must be unasked and
//! clear of the contact's line as above. Split invariance (the suite after @dudedagger42's
//! solidcraft-blend-track): the solid is the same with or without the splits, so the blend is
//! the unsplit body's. The pin's closed-form section looks one face past the split only, and
//! refuses these too.
//!
//! **About an axis (row `PF2351`).** A circular edge between faces turned about its axis
//! (a cylinder's rim on its disc, a boss's foot on its plate; [`crate::meridian::coaxial`]) has
//! the same section in every plane through the axis, so the same decision holds there: the
//! contact read at one station, and each split, a circle about the same axis, one point of the
//! section, farther from the contact's point there than the zone, its bound and the
//! tolerances. A band of a closed surface ends at its seam's one vertex on a split, where its
//! two seam pieces are joined.
//!
//! The blend then runs once, on a copy with the faces merged and each end edge joined to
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

use std::collections::BTreeMap;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, FaceId, Fin, UvSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::corner::BlendOptions;
use crate::flat::line_of;
use crate::insert::{blend_placed, reported_again};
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

/// A split a merge takes out, and the vertices at its ends where the edges left are joined.
pub(crate) struct Crossed {
    pub(crate) split: EdgeId,
    pub(crate) joins: Vec<VertexId>,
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
            let Some((faces, across)) = sides(body, edge) else {
                continue;
            };
            for face in faces {
                let read = past(body, edge, (face, across), ask, &asked, budget, cx)?;
                retried = retried.or(read.retried);
                let Some(crossed) = read.value else {
                    continue;
                };
                if let Some(on) = merged(body, asks, &crossed, asked, cx) {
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

/// The section every split is read in: square to a straight edge, or through the axis of a
/// circular one.
#[derive(Clone, Copy)]
enum Across {
    /// A straight edge along `d` between planes and cylinders: the pin's section.
    Line(Vec3),
    /// A circular edge about the axis through `o` along the unit `a`, between faces turned
    /// about it (planes square to it, coaxial cylinders and cones): every meridian section is
    /// the same (row `PF2351`).
    Turn(Point3, Vec3),
}

/// The two faces of `edge` and the section they are read in ([`Across`]): a straight edge
/// where each is a plane or a cylinder, the pin's section, or a circle where each is turned
/// about its axis ([`crate::meridian::coaxial`]); `None` otherwise.
fn sides(body: &Brep, edge: EdgeId) -> Option<([FaceId; 2], Across)> {
    let e = body.edge(edge)?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let fins: Vec<Fin> = e.fins().collect();
    let &[a, b] = fins.as_slice() else {
        return None;
    };
    if a.face == b.face {
        return None;
    }
    let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    let (sa, sb) = (surface(a.face)?, surface(b.face)?);
    let across = if let Some((_, d)) = line_of(curve, *interval, fine(body)) {
        let prismatic = |s: &Surface| matches!(s, Surface::Plane(_) | Surface::Cylinder(_));
        (prismatic(sa) && prismatic(sb)).then_some(Across::Line(d))?
    } else if let Curve::Circle(c) = curve {
        let (o, z) = (c.frame().origin(), Vec3::from(c.frame().z()));
        let tol = fine(body);
        let turned = |s: &Surface| crate::meridian::coaxial(s, o, z, tol);
        (turned(sa) && turned(sb)).then_some(Across::Turn(o, z))?
    } else {
        return None;
    };
    Some(([a.face, b.face], across))
}

/// The tolerance a line is read within: a net within a thousandth of the body's zone of one.
pub(crate) fn fine(body: &Brep) -> f64 {
    1e-3 * body.resolution().zone().mm()
}

/// The splits the ball of `ask` on `edge` lies past on the surface of `face`, nearest first,
/// each with the vertices at its ends: the far edge of `face` (a strip, [`beside`]) and of
/// each strip beyond it on the same surface (row `PF2351`), up to the face the contact lies
/// inside. `None` where the walk meets a face that is no strip, a split that is asked, or a
/// split nearer the contact's line than the zone, the contact's bound and the two lines'
/// tolerances (module docs).
#[allow(clippy::too_many_arguments)]
fn past(
    body: &Brep,
    edge: EdgeId,
    (face, across): (FaceId, Across),
    ask: &BlendAsk,
    asked: &impl Fn(EdgeId) -> bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Retried<Option<Vec<Crossed>>>, InsertError> {
    // the first strip and its split, before any contact is read
    let Some((first, _)) = beside(body, edge, face) else {
        return Ok(Retried {
            value: None,
            retried: None,
        });
    };
    if asked(first.id()) {
        return Ok(Retried {
            value: None,
            retried: None,
        });
    }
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
                value: None,
                retried,
            });
        }
        Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(_) => return Err(InsertError::Stopped),
    };
    let no = Retried {
        value: None,
        retried,
    };
    let station = contact.station;
    let Some(k) = contact.faces.iter().position(|f| *f == face) else {
        return Ok(no);
    };
    let (Some(&uv), Some(&foot)) = (station.uv().get(k), station.feet().get(k)) else {
        return Ok(no);
    };
    let fine = fine(body);
    let zone = body.resolution().zone().mm();
    let far = zone + station.bound() + 2.0 * fine;
    // whether the split lies farther from the contact than the zone, the contact's bound and
    // the two curves' tolerances, all along, in the section
    let clear = |split: &Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = split.shape() else {
            return false;
        };
        let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
        match across {
            Across::Line(d) => {
                if line_of(curve, *interval, fine).is_none() {
                    return false;
                }
                // the offset from the contact's line changes linearly along the split
                let off = |p: Point3| {
                    let w = p - foot;
                    w - d * w.dot(d)
                };
                let (a, b) = (off(a), off(b));
                let span = b - a;
                let dd = span.dot(span);
                let t = if dd > 0.0 {
                    (-a.dot(span) / dd).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                (a + span * t).length() > far
            }
            Across::Turn(o, z) => {
                // a circle about the axis is one point of the meridian section: its height
                // along the axis and its distance from it
                let meridian = |p: Point3| {
                    let w = p - o;
                    let h = w.dot(z);
                    (h, (w - z * h).length())
                };
                let Curve::Circle(c) = curve else {
                    return false;
                };
                let (h, r) = meridian(a);
                let coaxial = [b, curve.point(interval.mid()), c.frame().origin()]
                    .into_iter()
                    .zip([r, r, 0.0])
                    .all(|(p, want)| {
                        let (hp, rp) = meridian(p);
                        (hp - h).abs() <= fine && (rp - want).abs() <= fine
                    });
                let (hf, rf) = meridian(foot);
                coaxial && scx_num::fmath::hypot(h - hf, r - rf) > far
            }
        }
    };
    let mut crossed = Vec::new();
    let (mut near, mut on) = (edge, face);
    // each face is crossed at most once: a walk longer than the body's faces has turned back
    for _ in 0..body.faces().count() {
        let Some((split, strip)) = beside(body, near, on) else {
            return Ok(no);
        };
        if asked(split.id()) || !clear(&split) {
            return Ok(no);
        }
        let Some(beyond) = split.fins().map(|f| f.face).find(|f| *f != on) else {
            return Ok(no);
        };
        let Some(next) = body.face(beyond) else {
            return Ok(no);
        };
        crossed.push(Crossed {
            split: split.id(),
            // a band of a closed surface ends at its seam's one vertex on the split
            joins: {
                let [(v, _), (w, _)] = strip.ends;
                if v == w { vec![v] } else { vec![v, w] }
            },
        });
        if crate::trace::side_on(next, uv, None).ok() == Some(UvSide::Inside) {
            return Ok(Retried {
                value: Some(crossed),
                retried,
            });
        }
        (near, on) = (split.id(), beyond);
    }
    Ok(no)
}

/// The copy of `body` with the faces across each of `crossed`'s splits merged, in order, and
/// the two edges left at each split's end joined (a strip's end edges joined to those that
/// carry them on), and `asks` on it; `None` where an edge to join is asked for, is not
/// carried on by one edge on its own curve, or a merge would take another edge with it.
pub(crate) fn merged(
    body: &Brep,
    asks: &[BlendAsk],
    crossed: &[Crossed],
    asked: impl Fn(EdgeId) -> bool,
    cx: &Cx<'_>,
) -> Option<Merged> {
    let mut draft = body.edit();
    // each absorbed face and the face that took it, in the order of the merges
    let mut took: Vec<(FaceId, FaceId)> = Vec::with_capacity(crossed.len());
    for c in crossed {
        let made = draft
            .merge_faces_across(c.split, &std::collections::BTreeSet::new(), cx.doc)
            .ok()?;
        if made.removed != [c.split] {
            return None;
        }
        took.push((made.absorbed, made.survivor));
        for &v in &c.joins {
            let made = draft.join_edges_at_anew(v, cx.doc).ok()?;
            if asked(made.absorbed) || asked(made.survivor) {
                return None;
            }
        }
    }
    finished(draft, &took, asks, cx)
}

/// What each face of `took`, the one absorbed and the one that took it in, in the order of the merges, is part of
/// after them all.
pub(crate) fn survivors(took: &[(FaceId, FaceId)]) -> BTreeMap<FaceId, FaceId> {
    let mut into = BTreeMap::new();
    for &(absorbed, survivor) in took.iter().rev() {
        let last = into.get(&survivor).copied().unwrap_or(survivor);
        into.insert(absorbed, last);
    }
    into
}

/// [`Merged`] from `draft`, whose merges took each face of `took` into the one beside it, in
/// order; `None` where it does not finish or nothing was merged.
pub(crate) fn finished(
    draft: scx_brep::Draft,
    took: &[(FaceId, FaceId)],
    asks: &[BlendAsk],
    cx: &Cx<'_>,
) -> Option<Merged> {
    let (body, changes) = draft.finish(cx.doc).ok()?;
    let into = survivors(took);
    let kept = |f: FaceId| into.get(&f).copied().unwrap_or(f);
    let face = kept(took.last()?.1);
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
        face,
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
        corners,
        ends: _,
    } = cx.metered(budget, |cx| {
        blend_placed(
            &on.body,
            &on.asks,
            opts,
            crate::plan::Earlier::default(),
            cx,
        )
    })?;
    let report = reported_again(&done.body, &done.report, budget.used());
    let corners = crate::made_corner::traced(corners, &on.changes);
    let changes = on.changes.then(done.changes, &done.body, |o| o);
    Ok(Blended::new(
        Done::new(done.body, changes, report),
        made,
        corners,
    ))
}
