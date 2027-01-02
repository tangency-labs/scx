// Written for solidcorex. Apache-2.0.
//! A blend wider than the bevel its edge ends on, asked with a corner the crease trim does not
//! cut (row `PF8811`): a corner of three blends, a setback, or a concave edge at the same vertex.
//!
//! The blend stops at the bevel's foot ([`crate::narrow_end`], rules 1 and 2). The crease trim
//! makes that cap for convex chains whose corners are turns of two or ends; the build with
//! every other corner cuts an edge's end on its end face's plane. So here the end face is
//! moved out to the cap: what the bevel took off the part between itself and the cap is filled
//! in ([`filling`]), all the asks are blended on that part as they would be on any other, and the
//! fill is cut away again. The section the blend ends with then lies on
//! the cap, and beside the bevel it takes what its section takes of the part there.
//!
//! **Decided from the geometry**, before anything is built ([`carried`]):
//! - an end of a convex chain is capped past an end face narrower than its blend
//!   ([`crate::crease::narrow_ends`]);
//! - the plan holds a corner the trim does not cut: one of three blended edges or more, one that
//!   is set back or bridges to the round of a smaller edge built before it, or any of a concave chain;
//! - the blend there is of one size along a line, between faces that are planes as they stand,
//!   and the end face is bounded by lines, with no other asked edge at its corners.
//!
//! **A chain that overflows there** (rows `PF12152` and `PF12078`). A convex chain whose rail leaves its
//! face goes to the crease trim, which has a region for a round along a line or a circle and a cut where
//! two such meet. Where it has none ([`beyond_refused`]: the rim's corner is an ellipse because the walls
//! lean, the arc between two rounds is used up by them, the edge starts at a smooth corner), the part is
//! filled at the ends the blend is too deep for, and the chain is blended there as on any other part:
//! - past a bevel, as above;
//! - at a low end ([`low_ends`]): the end face is lower than the blend is deep, and the face below it
//!   draws back behind it. Filled in is what lies between that face and the end face's plane carried on
//!   down, as far as the blend reaches, so the edge ends where it did and the end face is deep enough.
//!
//! That piece and the rest of the face below are made one again after the cut: the edges and vertices the
//! fill made on its own sides go, and none of the part's, there or elsewhere ([`pieces_joined`]). Where a line
//! drawn across the face below runs under the fill, the end is refused ([`alone_below`]).
//!
//! The rest of the chain does not matter to the fill, so any the insert builds without the low end is
//! built with it.
//!
//! **Other solids.** One the fill can reach (by their boxes) is set aside before the fill and put
//! back after the cut as it was, told as itself ([`crate::set_aside`]): in the fill it would be
//! blended and cut away with it. Not asked where it touches the blended solid or shares a cavity with
//! it; refused where a concave chain's fill runs into it, and where a sheet, a wire or a lone vertex
//! is in the fill's reach or in a body with a solid to set aside.
//!
//! Every end so capped gets its fill before the one blend. Once the route is chosen, a step that
//! gives nothing is the blend's refusal ([`RollWhy::NarrowEnd`]), as it is where one of the
//! ends is not such a one, and, read before the blend, where something of the blended solid (an
//! arm, a rib) stands in the fill or against a side of it ([`sides_clear`]): the blend would run
//! into it. Corners taken apart into passes (Mixed ones) are not asked here: each pass is
//! read on its own.
//!
//! The end face goes with the fill and comes back with the cut: the new face is told as made
//! of the old one. Nothing here is sampled.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, Tool, split};
use scx_brep::op::{Cx, Done, Report, settle};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, Origins, VertexId,
};
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::{Plane, Surface};

use super::{
    Meter, OUTSIDE, Step, beside, edge_middle, faces_at, frame_square_to, join_run_on,
    splits_merged, then,
};
use crate::carry_on::own;
use crate::corner::{CornerEvent, CornerRoute};
use crate::crease::{EndLinks, NarrowEnd, Reach, beyond_refused, low_ends, narrow_ends};
use crate::flat::pay;
use crate::insert::{Blended, InsertError, OverOpeningWhy};
use crate::overflow::RollWhy;
use crate::plan::{Earlier, Plan};
use crate::set_aside::{Apart, apart};
use crate::{Bend, BlendAsk, BlendOptions, CornerKind, JoinKind};

mod clean;
use clean::{alone_below, pieces_joined};

/// What [`carried`] answers.
pub(crate) enum Past {
    /// No end is capped past a narrow face, or the crease trim is for the plan.
    Not,
    /// The faces of `edge` at its end on `face` are written as nets: the blend is asked again with
    /// them on their planes ([`crate::flat::run_out_flats`]).
    Nets {
        /// The edge.
        edge: EdgeId,
        /// Its end face.
        face: FaceId,
    },
    /// The blend.
    Made(Box<Blended>),
}

/// `asks` blended past the narrow ends of `plan` (module docs).
///
/// # Errors
///
/// [`InsertError::Unrolled`] with [`RollWhy::NarrowEnd`] where a step gives nothing; the
/// budget's, a stop's and a defect of the blend on the filled part.
pub(crate) fn carried(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    routes: &[(VertexId, CornerRoute)],
    (opts, earlier): (&BlendOptions, &[FaceId]),
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Past, InsertError> {
    let given = past_trim(plan, routes);
    let (mut ends, links) = (Vec::new(), &mut EndLinks::default());
    if given {
        ends = narrow_ends(body, plan, asks, Reach::Every, links, budget, cx)?;
    }
    if ends.is_empty()
        && one_pass(routes)
        && let Some(overflow) = crate::crease::leaves(body, plan, budget, cx.stop)?
    {
        if !given {
            ends = narrow_ends(body, plan, asks, Reach::Every, links, budget, cx)?;
        }
        // an end capped past its own narrow face is read there
        let capped: BTreeSet<EdgeId> = ends.iter().map(|end| end.edge).collect();
        let low = low_ends(body, plan, asks, links, budget, cx)?;
        ends.extend(low.into_iter().filter(|end| !capped.contains(&end.edge)));
        // perf: PF12152: the trim's sections and cut planes, read here and again by the trim where
        // it has them
        if !ends.is_empty() && !beyond_refused(body, plan, asks, overflow, budget, cx)? {
            return Ok(Past::Not);
        }
    }
    let Some(first) = ends.first() else {
        return Ok(Past::Not);
    };
    let net = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    if cx.promotes()
        && let Some(end) = ends
            .iter()
            .find(|end| net(end.face) && end.sides.into_iter().any(net))
    {
        return Ok(Past::Nets {
            edge: end.edge,
            face: end.face,
        });
    }
    let mut asked = BTreeSet::new();
    for e in asks.iter().flat_map(|a| &a.edges) {
        pay(1, budget, cx.stop)?;
        asked.insert(*e);
    }
    for end in &ends {
        if !stands(body, end, &asked, budget, cx)? {
            return Ok(Past::Not);
        }
    }
    let mark = cx.scratch.owed_mark();
    let mut meter = Meter::new(cx, budget.used(), false, None)?;
    let done = on_fills(
        body,
        plan,
        (asks, &asked),
        &ends,
        (opts, earlier),
        &mut meter,
        cx,
    );
    meter.settle(budget);
    let mut done = match done? {
        Some(Some(done)) => done,
        Some(None) => return Ok(Past::Not),
        None => {
            return Err(InsertError::Unrolled {
                overflow: Box::new(first.overflow()),
                why: RollWhy::NarrowEnd { face: first.face },
            });
        }
    };
    let work = meter.used();
    let warnings = settle(&mut done.done.body, cx.scratch, mark);
    let Blended {
        done,
        made,
        corners,
        ends: _,
    } = done;
    let report = Report::new(warnings, Vec::new(), Vec::new(), work);
    Ok(Past::Made(Box::new(Blended::new(
        Done::new(done.body, done.changes, report),
        made,
        corners,
    ))))
}

/// Whether every corner of `routes` is one that a single pass builds.
fn one_pass(routes: &[(VertexId, CornerRoute)]) -> bool {
    !routes.iter().any(|(_, r)| {
        matches!(
            r,
            CornerRoute::Built(CornerEvent::Mixed) | CornerRoute::Unsupported { .. }
        )
    })
}

/// Whether `plan`, built in one pass, holds a corner the crease trim does not cut
/// (`crate::crease`'s end cut takes turns of two, ends and a chain's own joins).
fn past_trim(plan: &Plan, routes: &[(VertexId, CornerRoute)]) -> bool {
    one_pass(routes)
        && (plan.chains().iter().any(|c| c.bend() == Bend::Concave)
            || plan.corners().iter().any(|c| {
                c.blended().len() > 2
                    || !matches!(
                        c.kind(),
                        CornerKind::Turn | CornerKind::End(_) | CornerKind::Join(JoinKind::Plain)
                    )
            })
            || routes
                .iter()
                .any(|(_, r)| !matches!(r, CornerRoute::Built(_))))
}

/// Whether the fill is for `end` (module docs).
///
/// # Errors
///
/// A spent budget or a stop: each edge read at the end face's corners is paid.
fn stands(
    body: &Brep,
    end: &NarrowEnd,
    asked: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let flat = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    };
    let Some(face) = body.face(end.face) else {
        return Ok(false);
    };
    if end.low.is_some() {
        // its edges are read as it is found
        return Ok(end.sides.into_iter().chain([end.face]).all(flat));
    }
    // the end face is made again as a plane
    if !(end.even && end.sides.into_iter().all(flat) && (cx.promotes() || flat(end.face))) {
        return Ok(false);
    }
    for u in face.uses() {
        pay(1, budget, cx.stop)?;
        for v in u.edge().ends() {
            let Some(x) = body.vertex(v) else {
                return Ok(false);
            };
            for e in x.edges() {
                pay(1, budget, cx.stop)?;
                if e.id() != end.edge && asked.contains(&e.id()) {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

/// Whether an arm of `body` stands in one of the crease trim's `tools` past a narrow end of `plan`
/// (row `PF9243`): in the room the end face leaves empty before the cap, where the tool runs on
/// beside it. One clear of the tools is no matter to the trim.
///
/// First what a tool takes past the end face, before the cap ([`ahead`]), is met with the body:
/// where that is nothing, there is no arm, whatever bounds the end face. Where it is something, it is
/// an arm or the part going on past the end face's own sides, which the room tells apart
/// ([`filling`], an end face bounded by lines). **What is not read is not clear**: with no room, or
/// a Boolean refused, the answer is that something stands there.
///
/// perf: PF9243: the ends of [`narrow_ends`] read again; at a capped one two cuts of each tool and a
/// Boolean with the body, and where something is met, the room's prism and cuts, one Boolean with the
/// body and one more a tool.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn arm(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    tools: &[&Brep],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let links = &mut EndLinks::default();
    let ends = narrow_ends(body, plan, asks, Reach::Every, links, budget, cx)?;
    if ends.is_empty() {
        return Ok(false);
    }
    let mut meter = Meter::new(cx, budget.used(), false, None)?;
    let found = arm_at(body, &ends, tools, &mut meter, cx);
    meter.settle(budget);
    Ok(found? == Some(true))
}

/// [`arm`] at `ends`.
fn arm_at(
    body: &Brep,
    ends: &[NarrowEnd],
    tools: &[&Brep],
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<bool> {
    for end in ends {
        let Some(vertex) = body.vertex(end.vertex).map(scx_brep::Vertex::point) else {
            return Ok(Some(true));
        };
        let mut met = Vec::new();
        for &tool in tools {
            let clear = match ahead(tool, (end, vertex), m, cx)? {
                Some(Ahead::Nothing) => true,
                Some(Ahead::Piece(piece)) => apart_from(body, &piece, m, cx)?,
                None => false,
            };
            if !clear {
                met.push(tool);
            }
        }
        if met.is_empty() {
            continue;
        }
        let Some(room) = filling(body, end, m, cx)? else {
            return Ok(Some(true));
        };
        let Some(within) = m.op(body, &room, BooleanOp::Intersect, cx)? else {
            return Ok(Some(true));
        };
        if within.body.faces().next().is_none() {
            continue;
        }
        for tool in met {
            if !apart_from(&within.body, tool, m, cx)? {
                return Ok(Some(true));
            }
        }
    }
    Ok(Some(false))
}

/// Whether `a` and `b` have no material in common; not where the Boolean does not tell.
fn apart_from(a: &Brep, b: &Brep, m: &mut Meter, cx: &mut Cx<'_>) -> Result<bool, InsertError> {
    let common = m.op(a, b, BooleanOp::Intersect, cx)?;
    Ok(common.is_some_and(|c| c.body.faces().next().is_none()))
}

/// What a tool has past an end face ([`ahead`]).
enum Ahead {
    Nothing,
    Piece(Brep),
}

/// The part of `tool` past the plane of `end`'s face and before the cap; `None` where a cut is not
/// made.
fn ahead(
    tool: &Brep,
    (end, vertex): (&NarrowEnd, Point3),
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<Ahead> {
    let mut piece = tool.clone();
    for (at, normal) in [(vertex, end.normal), (end.cap.at, end.cap.normal)] {
        let Some(plane) = frame_square_to(at, normal).map(|f| Surface::Plane(Plane::new(f))) else {
            return Ok(None);
        };
        let sides = m.run(
            cx,
            |cx| split(&piece, &Tool::Surface(&plane), cx),
            |r| r.as_ref().map_or(0, |s| s.done.report.work),
        )?;
        let sides = match sides {
            Ok(sides) => sides,
            Err(e) => return m.failed(e.kind(), || OverOpeningWhy::Boolean(e), cx),
        };
        if sides.front.is_empty() {
            return Ok(Some(Ahead::Nothing));
        }
        if !sides.back.is_empty() {
            let Ok((front, _)) = sides.done.body.part(&sides.front, cx.doc) else {
                return Ok(None);
            };
            piece = front;
        }
    }
    Ok(Some(Ahead::Piece(piece)))
}

/// The asks blended past `ends`, the solids the fills reach set aside meanwhile; `Some(None)`
/// where a solid in reach cannot be set aside, and `None` where a sheet, a wire or a lone vertex
/// would be lost ([`Apart::Loose`]), the part stands in a fill or against its side (module docs), read before anything is blended, or a step gives nothing.
fn on_fills(
    body: &Brep,
    plan: &Plan,
    (asks, asked): (&[BlendAsk], &BTreeSet<EdgeId>),
    ends: &[NarrowEnd],
    how: (&BlendOptions, &[FaceId]),
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<Option<Blended>> {
    let mut fills = Vec::with_capacity(ends.len());
    for end in ends {
        let Some(fill) = filling(body, end, m, cx)? else {
            return Ok(None);
        };
        fills.push(fill);
    }
    let picked = |e: EdgeId| asked.contains(&e);
    let boxes: Vec<_> = fills.iter().map(Brep::bounding_box).collect();
    let set_aside = match apart(body, &picked, &boxes, cx) {
        Apart::Whole => None,
        Apart::Aside(parts) => Some(parts),
        Apart::Joined => return Ok(Some(None)),
        Apart::Loose => return Ok(None),
    };
    let part = set_aside.as_ref().map_or(body, |parts| &parts.part);
    for fill in &fills {
        let Some(within) = m.op(part, fill, BooleanOp::Intersect, cx)? else {
            return Ok(None);
        };
        if within.body.faces().next().is_some() {
            return Ok(None);
        }
    }
    let Some(mut done) = built(part, asks, ends, &fills, how, m, cx)? else {
        return Ok(None);
    };
    match set_aside {
        None => Ok(Some(Some(done))),
        Some(parts) => {
            // a concave chain's fill may run into it: nothing else is added to the part
            let rest = &parts.rest;
            if plan.chains().iter().any(|c| c.bend() != Bend::Convex) {
                let Some(met) = m.op(&done.done.body, rest, BooleanOp::Intersect, cx)? else {
                    return Ok(None);
                };
                if met.body.faces().next().is_some() {
                    return Ok(None);
                }
            }
            done.done.body = parts.put_back(&done.done.body, &mut done.done.changes, cx)?;
            Ok(Some(Some(done)))
        }
    }
}

/// What the end face of `end` leaves empty before its cap: the end face's outline swept along the
/// run-out, beside the end face's outer side, up to the cap. At a low end the piece of the
/// face below it that the blend reaches is swept so, up to the end face's plane.
fn filling(body: &Brep, end: &NarrowEnd, m: &mut Meter, cx: &mut Cx<'_>) -> Step<Brep> {
    let Some(at) = body.vertex(end.vertex).map(scx_brep::Vertex::point) else {
        return Ok(None);
    };
    let Some(frame) = frame_square_to(at, end.out) else {
        return Ok(None);
    };
    let (o, x, y) = (frame.origin(), Vec3::from(frame.x()), Vec3::from(frame.y()));
    let outline = match end.low {
        None => outline(body, end.face, &frame, cx),
        Some([a, b]) => {
            let seen = |v: Vec3| Point2::new(v.dot(x), v.dot(y));
            let mut four = vec![seen(Vec3::ZERO), seen(a), seen(a + b), seen(b)];
            if x.cross(y).dot(a.cross(b)) < 0.0 {
                four.reverse();
            }
            Some(four)
        }
    };
    let Some(outline) = outline else {
        return Ok(None);
    };
    let z: Vec3 = frame.z().into();
    // how far along the run-out the plane through `q` square to `n` is beside each corner
    let reach = |q: Point3, n: Vec3| {
        let run = n.dot(z);
        outline
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], p| {
                let t = (q - (o + x * p.x + y * p.y)).dot(n) / run;
                [a.min(t), b.max(t)]
            })
    };
    let [low, high] = reach(at, end.normal);
    let deep = (end.cap.at - at).dot(z);
    // room past the two planes for the cuts by them, as deep as the end face
    let room = (high - low).max(deep);
    let top = match end.cap.on {
        None => deep,
        Some(_) => reach(end.cap.at, end.cap.normal)[1] + room,
    };
    if !(low.is_finite() && top.is_finite() && top > low - room) {
        return Ok(None);
    }
    let sides = outline
        .iter()
        .zip(outline.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(*a, *b))
        .collect();
    let Some(column) = m.prism(&frame, sides, Vec::new(), [low - room, top], cx)? else {
        return Ok(None);
    };
    let plane = |q: Point3, n: Vec3| frame_square_to(q, n).map(|f| Surface::Plane(Plane::new(f)));
    let Some(face) = plane(at, end.normal) else {
        return Ok(None);
    };
    let Some(past) = beside(&column, &face, true, m, cx)? else {
        return Ok(None);
    };
    if end.cap.on.is_none() {
        return Ok(Some(past));
    }
    let Some(cap) = plane(end.cap.at, end.cap.normal) else {
        return Ok(None);
    };
    beside(&past, &cap, true, m, cx)
}

/// The outer outline of the flat `face`, its corners seen along `frame`'s z, counterclockwise;
/// `None` where an edge of it is no line.
fn outline(body: &Brep, face: FaceId, frame: &Frame, cx: &Cx<'_>) -> Option<Vec<Point2>> {
    let tol = cx.doc.resolution().approx().mm();
    let (o, x, y) = (frame.origin(), Vec3::from(frame.x()), Vec3::from(frame.y()));
    let area = |c: &[Point2]| {
        c.iter()
            .zip(c.iter().cycle().skip(1))
            .map(|(a, b)| a.x * b.y - b.x * a.y)
            .sum::<f64>()
    };
    let mut best: Option<(f64, Vec<Point2>, bool)> = None;
    for l in body.face(face)?.loops() {
        let mut corners = Vec::new();
        let mut lines = true;
        for u in l.uses() {
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                lines = false;
                continue;
            };
            lines &= crate::flat::line_of(curve, *interval, tol).is_some();
            let p = u.start().point() - o;
            corners.push(Point2::new(p.dot(x), p.dot(y)));
        }
        let a = area(&corners);
        if best.as_ref().is_none_or(|(b, ..)| a.abs() > b.abs()) {
            best = Some((a, corners, lines));
        }
    }
    let (a, mut corners, lines) = best?;
    if !lines || corners.len() < 3 {
        return None;
    }
    if a < 0.0 {
        corners.reverse();
    }
    Some(corners)
}

/// `body` with `fills` at `ends` joined to it, the edges and faces they run on along as one; `None`
/// where a step gives nothing or something of the part stands against a fill.
fn filled(
    body: &Brep,
    ends: &[NarrowEnd],
    fills: &[Brep],
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<(Brep, Changes)> {
    let mut filled = body.clone();
    let mut before: Option<Changes> = None;
    for (fill, end) in fills.iter().zip(ends) {
        let Some(joined) = m.op(&filled, fill, BooleanOp::Union, cx)? else {
            return Ok(None);
        };
        let Some(at) = body.vertex(end.vertex).map(scx_brep::Vertex::point) else {
            return Ok(None);
        };
        if sides_clear(fill, at, end, &joined.body, m, cx)? != Some(true) {
            return Ok(None);
        }
        if end.low.is_some()
            && !alone_below(
                &filled,
                (end.face, at, end.normal),
                &joined.changes,
                &mut payer(m, cx),
            )?
        {
            return Ok(None);
        }
        before = Some(then(before, joined.changes, &joined.body));
        filled = joined.body;
    }
    // the asked edge and its faces run on into the fill as one
    let Some((merged, merges)) = splits_merged(filled, fills, m, cx)? else {
        return Ok(None);
    };
    let before = then(before, merges, &merged);
    let mut on_fill = Vec::new();
    for (v, q) in merged
        .vertices()
        .map(|v| (v.id(), v.point()))
        .collect::<Vec<_>>()
    {
        for fill in fills {
            if m.class(fill, q, cx)?.is_some_and(|c| c != OUTSIDE) {
                on_fill.push(v);
                break;
            }
        }
    }
    let Some((filled, joins)) = join_run_on(merged, &on_fill, cx) else {
        return Ok(None);
    };
    let changes = before.then(joins, &filled, |o| o);
    Ok(Some((filled, changes)))
}

/// The meter's payer ([`clean::Pay`]): the stop looked at, the work charged, and what is left answered.
fn payer<'a>(
    m: &'a mut Meter,
    cx: &'a mut Cx<'_>,
) -> impl FnMut(u64) -> Result<u64, InsertError> + 'a {
    |work| {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        m.charge(work, cx)?;
        Ok(m.budget.remaining())
    }
}

/// The asks blended on the part with `fills` at `ends`, which stand clear of it, the fills cut
/// away again; `None` where a step gives nothing. The faces an earlier pass made are the same
/// blend's on the filled part too (row `PF9234`).
fn built(
    body: &Brep,
    asks: &[BlendAsk],
    ends: &[NarrowEnd],
    fills: &[Brep],
    (opts, earlier): (&BlendOptions, &[FaceId]),
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<Blended> {
    let point = |end: &NarrowEnd| body.vertex(end.vertex).map(scx_brep::Vertex::point);
    let Some((filled, before)) = filled(body, ends, fills, m, cx)? else {
        return Ok(None);
    };
    if !run_on(body, &filled, asks, ends) {
        return Ok(None);
    }
    let made: Vec<FaceId> = (earlier.iter())
        .flat_map(|&f| before.faces.kept(f))
        .collect();
    let earlier = Earlier::of(opts, &made, &[]);
    let blended = m.run(
        cx,
        |cx| crate::insert::blend_after(&filled, asks, opts, earlier, cx),
        |r| r.as_ref().map_or(0, |b| b.done.report.work),
    )?;
    let Blended {
        done,
        mut made,
        mut corners,
        ends: _,
    } = match blended {
        Ok(done) => done,
        // a stop, the budget's end or a defect is the answer
        Err(e) if e.is_final() || e.kind() == ErrorKind::Defect => {
            let picks = crate::insert::picks_themselves(asks);
            return Err(e.end_as_asked(body, (&filled, &before), &picks, 0));
        }
        Err(_) => return Ok(None),
    };
    let mut changes = before.then(done.changes, &done.body, |o| o);
    let mut out = done.body;
    // each end face that comes back, with the face it was
    let mut back: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for (tool, end) in fills.iter().zip(ends) {
        let Some(cut) = m.op(&out, tool, BooleanOp::Subtract, cx)? else {
            return Ok(None);
        };
        crate::keep_features::carry_made(&mut made, &mut corners, &cut.changes, &cut.body);
        let old: Vec<FaceId> = tool
            .faces()
            .filter(|f| point(end).is_some_and(|at| lies_on(tool, f.id(), at, end.normal)))
            .map(scx_brep::Face::id)
            .collect();
        let mut pieces = Vec::new();
        for (f, os) in &cut.changes.faces.created {
            let of_end = |o: &Origin| matches!(*o, Origin::Operand(k, Entity::Face(g)) if k == Operand::from_raw(1) && old.contains(&g));
            if os.iter().any(of_end) {
                pieces.push(*f);
                back.insert(*f, end.face);
            }
        }
        changes = changes.then(cut.changes, &cut.body, |o| o);
        out = cut.body;
        // the piece of the face below a low end, and that face, one again
        if let (Some([a, b]), Some(at)) = (end.low, point(end)) {
            let sides = [(at + a, b), (at + b, a)];
            let doc = *cx.doc;
            let pay = &mut payer(m, cx);
            if let Some((whole, merges)) = pieces_joined(&out, &pieces, sides, &changes, doc, pay)?
            {
                crate::keep_features::carry_made(&mut made, &mut corners, &merges, &whole);
                for f in pieces {
                    if let ([one], Some(was)) = (&merges.faces.kept(f)[..], back.remove(&f)) {
                        back.insert(*one, was);
                    }
                }
                changes = changes.then(merges, &whole, |o| o);
                out = whole;
            }
        }
    }
    if made.is_empty() {
        return Ok(None);
    }
    let mut changes = own(changes, &made);
    for (f, os) in &mut changes.faces.created {
        if let Some(was) = back.get(f) {
            *os = Origins::new(vec![Origin::Face(*was)]);
        }
    }
    let report = Report::new(Vec::new(), Vec::new(), Vec::new(), m.used());
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        made,
        corners,
    )))
}

/// Whether nothing of the part stands against a side of `fill` in `joined`, the part with it: off
/// the plane of `end`'s face, through `at`, the corners in or on the fill are its own, all of them.
/// What stands against a side has a corner there, or parts or covers an edge of the fill.
fn sides_clear(
    fill: &Brep,
    at: Point3,
    end: &NarrowEnd,
    joined: &Brep,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<bool> {
    let tol = fill.resolution().approx().mm();
    let off = |b: &Brep| -> Vec<Point3> {
        b.vertices()
            .map(scx_brep::Vertex::point)
            .filter(|p| (*p - at).dot(end.normal).abs() > tol)
            .collect()
    };
    let held = |p: Point3, among: &[Point3]| among.iter().any(|q| p.distance(*q) <= tol);
    let (own, now) = (off(fill), off(joined));
    if !own.iter().all(|&p| held(p, &now)) {
        return Ok(Some(false));
    }
    for p in now {
        if !held(p, &own) && m.class(fill, p, cx)?.is_none_or(|c| c != OUTSIDE) {
            return Ok(Some(false));
        }
    }
    Ok(Some(true))
}

/// Whether every asked edge is still itself on `filled`, and each of `ends`' runs on past where
/// it ended: to the cap's plane, and not cut before it.
fn run_on(body: &Brep, filled: &Brep, asks: &[BlendAsk], ends: &[NarrowEnd]) -> bool {
    let kept = asks
        .iter()
        .flat_map(|a| &a.edges)
        .all(|&e| filled.edge(e).is_some());
    kept && ends.iter().all(|end| {
        let (Some(at), Some(e)) = (body.vertex(end.vertex), filled.edge(end.edge)) else {
            return false;
        };
        let along = |p: Point3| (p - at.point()).dot(end.out);
        let [a, b] = [e.start().point(), e.end().point()];
        let last = if along(a) > along(b) { a } else { b };
        let tol = filled.resolution().approx().mm();
        if end.low.is_some() {
            // the edge ends where it did, on the end face run on down
            let (Some(was), Some(on)) = (body.edge(end.edge), end.cap.on) else {
                return false;
            };
            let old = [was.start().point(), was.end().point()];
            return edge_middle(filled, end.edge).is_some()
                && [e.start(), e.end()]
                    .into_iter()
                    .all(|x| old.iter().any(|p| p.distance(x.point()) <= tol))
                && filled.face(on).is_some();
        }
        along(last) > tol
            && (last - end.cap.at).dot(end.cap.normal).abs() <= tol
            && edge_middle(filled, end.edge).is_some()
            && faces_at(filled, e.start().id()).len() >= 3
            && faces_at(filled, e.end().id()).len() >= 3
    })
}

/// Whether `face` of `tool` lies on the plane through `at` square to `n`.
fn lies_on(tool: &Brep, face: FaceId, at: Point3, n: Vec3) -> bool {
    let tol = tool.resolution().approx().mm();
    corners(tool, face)
        .iter()
        .all(|p| (*p - at).dot(n).abs() <= tol)
}

/// The corners of `face` of `body`.
fn corners(body: &Brep, face: FaceId) -> Vec<Point3> {
    body.face(face)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .map(|u| u.start().point())
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::{Span, extrude};
    use scx_num::budget::Stop;
    use scx_num::units::Length;
    use scx_planar::Region;

    use super::*;
    use crate::Size;

    /// Row `PF8811`: the edge run on into the fill is taken only where it ends on the cap's plane,
    /// one square to the edge and one that leans.
    #[test]
    fn an_edge_that_ends_off_the_caps_plane_is_not_run_on() {
        let doc = Document::default();
        let mm = Length::from_mm;
        for past in [
            &[[-63.0, 7.0], [-73.0, 7.0]][..],
            &[[-63.0, 7.0], [-63.3, 4.0], [-73.0, 4.0]],
        ] {
            let mut pts = vec![
                Point2::new(0.0, -10.0),
                Point2::new(0.0, 10.0),
                Point2::new(-60.0, 10.0),
            ];
            pts.extend(past.iter().map(|p| Point2::new(p[0], p[1])));
            pts.extend(past.iter().rev().map(|p| Point2::new(p[0], -p[1])));
            pts.push(Point2::new(-60.0, -10.0));
            let sides = (pts.iter().zip(pts.iter().cycle().skip(1)))
                .map(|(a, b)| Segment::line(*a, *b))
                .collect();
            let region = Region::new(sides, vec![], doc.resolution()).unwrap();
            let mut plain = PlainCx::new();
            let cx = &mut plain.cx(&doc);
            let body = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(20.0)), cx)
                .unwrap()
                .body;
            let edge = edge_middle;
            let long = body.edges().map(scx_brep::Edge::id).find(|&e| {
                edge(&body, e).is_some_and(|p| p.distance(Point3::new(-30.0, -10.0, 0.0)) < 1e-9)
            });
            let asks = [BlendAsk {
                edges: vec![long.unwrap()],
                size: Size::Radius(mm(4.0)),
                section: scx_surface::blend::Section::Circle,
            }];
            let budget = &mut Budget::unlimited();
            let tol = doc.resolution().approx();
            let plan = crate::plan::plan(&body, &asks, tol, budget, &Stop::new()).unwrap();
            let links = &mut EndLinks::default();
            let ends = narrow_ends(&body, &plan, &asks, Reach::Every, links, budget, cx).unwrap();
            assert_eq!(ends.len(), 1);
            let end = ends[0];
            assert_eq!(end.cap.on.is_some(), past.len() == 3);
            let m = &mut Meter::new(cx, 0, false, None).unwrap();
            let fill = filling(&body, &end, m, cx).unwrap().unwrap();
            let (on, _) = filled(&body, &ends, &[fill], m, cx).unwrap().unwrap();
            assert!(run_on(&body, &on, &asks, &[end]));
            // the cap a hair further out, nearer, and turned about a point of it off the edge
            for out in [1e-3, -1e-3] {
                let mut off = end;
                off.cap.at += end.out * out;
                assert!(!run_on(&body, &on, &asks, &[off]), "{past:?}, {out}");
            }
            let mut turned = end;
            turned.cap.at = Point3::new(-63.0, -7.0, 0.0);
            assert!(run_on(&body, &on, &asks, &[turned]));
            turned.cap.normal = (end.cap.normal + Vec3::Y * 1e-3)
                .normalized()
                .unwrap()
                .into();
            assert!(!run_on(&body, &on, &asks, &[turned]), "{past:?}, turned");
            // and an edge not run on at all
            assert!(!run_on(&body, &body, &asks, &[end]));
        }
    }
}
