// Written for solidcorex. Apache-2.0.
//! A picked edge that ends where only part of its blend's section stands on the end face (row
//! `PF12084`): the upper block of a step stands out over the lower one, so that the edge's end face is
//! the small underside there, while a side of the edge goes on down the lower block. The blend's foot on
//! that side passes the underside and is still on the side: nothing ends it there but the plane of the
//! underside.
//!
//! **The end** is that plane carried on: what the section takes past the underside bares the lower
//! block's top, a ledge flush with the underside. The lower block is not touched. So the part is the one
//! the same blend gives on the upper block alone, joined to the lower one after.
//!
//! **Where it applies** is read before any blend, off the sides alone: the foot of the section on the
//! end face's plane lies inside the side's face, clear of its boundary, while the other foot stands on the
//! line in which that plane ends its side ([`on_end`]). An edge there that is recorded off its faces, as an
//! import's may be, is taken for that line as far beside it as its record says (row `PF12829`): what goes on
//! past its end is a ledge. An end face that leans on
//! past the vertex has its own rule ([`crate::narrow_end`]), one that goes on smoothly into another
//! face is one wall with it ([`carries_on`]), a side that goes on past the end face only as far as the wall
//! the edge's other end runs into stands out there is none the blend goes along ([`behind_the_start`]), and
//! where another pick ends on the end face as near as
//! the two blends reach, or runs along a side as near, they settle the corner between them. Where an
//! end is not read (a law, a curved side, a foot elsewhere on a boundary) the blend is held against the end
//! face's plane after it is made ([`held`]).
//!
//! **How it is built**: as the flat end beside an opening ([`super::beside_openings`]), with nothing to
//! fill: a notch is cut under the plane, the blend ends on it, and the notch's material is put back.

mod passage;

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::super::slot::Slot;
use super::super::{
    FIND, Quadric, Stands, closest_to_point, end_onward, free_ends_paid, pay, stands,
};
use super::{Feet, Forms, LoneEnd, Side, about, allowance, resolved, stands_off};
use crate::carry_on::{stopped, stops};
use crate::foot::off_faces;
use crate::insert::{Blended, InsertError};
use crate::past_wall::{pay_edge, range};
use crate::plan::{Character, character};
use crate::{Bend, BlendAsk, CornerKind, EndKind, Size};

use passage::runs_under;

/// An end whose blend may pass its end face, which [`ledge_ends`] could not settle: the ordinary blend
/// is made there and held against the plane after ([`held`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Open {
    edge: EdgeId,
    v: VertexId,
    faces: [FaceId; 2],
    /// The faces as planes, cylinders or cones, where they are.
    forms: [Option<Quadric>; 2],
    at: Point3,
    /// The end face's outward normal.
    out: Vec3,
}

/// What [`end`] reads.
enum Read {
    /// The end face ends the blend, or another rule does.
    Ends,
    /// The blend passes it.
    Passes(Box<LoneEnd>),
    /// Not told from the sides.
    Open(Open),
}

/// `made`, the blend of the whole call by whatever route, refused at an end of `open` where it may have
/// run on under the end face ([`passage`]): the lower block is cut through there. `before` is the scratch's count from which this call is charged.
///
/// # Errors
///
/// As said; a spent budget and a stop.
pub(crate) fn held(
    body: &Brep,
    mut made: Blended,
    open: &[Open],
    before: u64,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    if open.is_empty() {
        return Ok(made);
    }
    let spent = cx.scratch.charged().saturating_sub(before);
    let mut budget = Budget::new(cx.settings.budget.saturating_sub(spent));
    let under = runs_under(body, &made, open, &mut budget, cx);
    cx.scratch.note_charged(budget.uncounted());
    made.done.report.work += budget.used();
    match under? {
        None => Ok(made),
        Some(vertex) => Err(InsertError::Corner {
            vertex,
            kind: CornerKind::End(EndKind::RunsOut),
        }),
    }
}

/// Whether the end face `wall` of `e` at `v` goes on smoothly into another face where it stops along
/// one of the `faces` beside the edge: the two are one wall there and the blend is cut by both in turn
/// ([`crate::turned_back::end_face_runs_on`], a rib's side that runs into its foot's round).
fn carries_on(
    body: &Brep,
    (e, v, faces): (EdgeId, VertexId, [FaceId; 2]),
    wall: FaceId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let on = |x: scx_brep::Edge<'_>, f: FaceId| x.fins().any(|u| u.face == f);
    for side in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
        pay(1, budget, cx)?;
        if side.id() == e || !on(side, wall) || !faces.iter().any(|f| on(side, *f)) {
            continue;
        }
        let far = side.ends().into_iter().find(|w| *w != v);
        for next in far
            .and_then(|w| body.vertex(w))
            .into_iter()
            .flat_map(scx_brep::Vertex::edges)
        {
            pay(1, budget, cx)?;
            if next.id() == side.id() || !on(next, wall) {
                continue;
            }
            let (Some(far), sin) = (far, crate::turned_back::RUN_ON_SIN) else {
                continue;
            };
            let read = crate::corner::tangent_within(body, next.id(), far, sin, budget, cx.stop)
                .map_err(|x| match x {
                    crate::TraceError::Stopped => stopped(ErrorKind::Cancelled, cx),
                    _ => stopped(ErrorKind::Exhausted, cx),
                })?;
            if let Some(owed) = read.retried {
                cx.scratch.owe(owed, None);
            }
            if read.value {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The ends of the picked edges of `asks` whose blend passes its end face on a side that goes on
/// ([module docs](self)). Only a straight convex edge between flat faces, or cylinders along it, that
/// ends alone on one flat face looking away from it is read, at one constant size. `known` are the ends
/// and slots at openings, read before, and `before` the scratch's count from which this call is charged.
///
/// # Errors
///
/// A spent budget and a stop.
// perf: PF12084: at each free end of a pick on one flat face, the forms of three faces and a point held
// against the end face's edge on each side; where it is off it, against the side and its edges; where the
// blend passes the end face, the edges of both sides, the picked ones measured
pub(crate) fn ledge_ends(
    body: &Brep,
    asks: &[BlendAsk],
    known: (&[LoneEnd], &[Slot]),
    before: u64,
    forms: &mut Forms,
    cx: &mut Cx<'_>,
) -> Result<(Vec<LoneEnd>, Vec<Open>), InsertError> {
    let spent = cx.scratch.charged().saturating_sub(before);
    let mut budget = Budget::new(cx.settings.budget.saturating_sub(spent));
    let found = read(body, asks, known, forms, &mut budget, cx);
    cx.scratch.note_charged(budget.uncounted());
    found
}

/// [`ledge_ends`] on `budget`.
pub(super) fn read(
    body: &Brep,
    asks: &[BlendAsk],
    (lone, slots): (&[LoneEnd], &[Slot]),
    forms: &mut Forms,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Vec<LoneEnd>, Vec<Open>), InsertError> {
    let mut items = 0;
    let mut ask_of: BTreeMap<EdgeId, &BlendAsk> = BTreeMap::new();
    for (e, a) in asks
        .iter()
        .flat_map(|a| a.edges.iter().map(move |e| (*e, a)))
    {
        few(1, &mut items, budget, cx)?;
        ask_of.insert(e, a);
    }
    let picked: Vec<EdgeId> = ask_of.keys().copied().collect();
    // the edges at each vertex are looked up in a table of the whole body, made where it is asked first
    let table = body.edge_slots().saturating_add(body.vertex_slots());
    few(table as u64, &mut items, budget, cx)?;
    let ends = free_ends_paid(body, &picked, || few(1, &mut items, budget, cx))?;
    // the picks' ends on each end face
    let mut on_wall: BTreeMap<FaceId, Vec<VertexId>> = BTreeMap::new();
    for at in &ends {
        few(1, &mut items, budget, cx)?;
        on_wall.entry(at.3).or_default().push(at.1);
    }
    // an end at an opening is that opening's
    let mut taken: BTreeSet<(EdgeId, VertexId)> = BTreeSet::new();
    let mut walls: BTreeSet<FaceId> = BTreeSet::new();
    for l in lone {
        pay(1, budget, cx)?;
        taken.insert((l.edge, l.v));
    }
    for f in slots.iter().flat_map(Slot::faces) {
        pay(1, budget, cx)?;
        walls.insert(*f);
    }
    let (mut out, mut open) = (Vec::new(), Vec::new());
    for at in ends {
        if taken.contains(&(at.0, at.1)) || walls.contains(&at.3) {
            continue;
        }
        let Some(ask) = ask_of.get(&at.0) else {
            continue;
        };
        let found = match end(body, ask, at, forms, (&mut items, budget), cx)? {
            Read::Ends => continue,
            Read::Open(at) => {
                open.push(at);
                continue;
            }
            Read::Passes(found) => *found,
        };
        // another pick's end on the face as near as two blends of this size reach
        let mut met = false;
        for w in on_wall.get(&found.wall).into_iter().flatten() {
            pay(1, budget, cx)?;
            let near = body.vertex(*w).map(|w| w.point().distance(found.at));
            met |= *w != found.v && near.is_some_and(|d| d < found.gap);
        }
        // or another pick along a side, not from this end on, as near as its own blend and this one's:
        // it may take the side the ledge would stand on
        for u in
            at.2.iter()
                .filter_map(|f| body.face(*f))
                .flat_map(Face::loops)
                .flat_map(scx_brep::Loop::uses)
        {
            pay(1, budget, cx)?;
            let other = u.edge();
            if other.id() == found.edge || other.ends().contains(&found.v) {
                continue;
            }
            let Some(theirs) = ask_of.get(&other.id()) else {
                continue;
            };
            let within = super::constant(&theirs.size).map_or(f64::INFINITY, f64::abs) + found.gap;
            let d = closest_to_point(body, &[], &[other.id()], found.at, budget, cx.stop);
            match d {
                Ok(c) => met |= c.is_none_or(|c| c.distance.mm() < within),
                Err(x) if stops(x.kind()) => return Err(stopped(x.kind(), cx)),
                Err(_) => met = true,
            }
        }
        if met {
            open.push(Open {
                edge: found.edge,
                v: found.v,
                faces: at.2,
                forms: quadrics(body, at.2, forms, budget, cx)?,
                at: found.at,
                out: found.plane.1,
            });
        } else {
            out.push(found);
        }
    }
    Ok((out, open))
}

/// How many short reads, a record looked up or a pole held against a line, are a unit: about what one
/// enclosure of a curve costs.
const SHORT: u64 = 64;

/// Pays for `n` more short reads, [`SHORT`] of them a unit, before they are made: `items` counts them.
fn few(n: u64, items: &mut u64, budget: &mut Budget, cx: &Cx<'_>) -> Result<(), InsertError> {
    let to = items.saturating_add(n);
    let units = to.div_ceil(SHORT) - items.div_ceil(SHORT);
    if units > 0 {
        pay(units, budget, cx)?;
    }
    *items = to;
    Ok(())
}

/// The two `faces` as planes, cylinders or cones, where they are.
fn quadrics(
    body: &Brep,
    [a, b]: [FaceId; 2],
    forms: &mut Forms,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<[Option<Quadric>; 2], InsertError> {
    Ok([
        forms.quadric(body, a, budget, cx)?,
        forms.quadric(body, b, budget, cx)?,
    ])
}

/// How far the end `w` of an edge recorded `off` its faces may stand off them: as far as either record says.
fn end_off(body: &Brep, w: VertexId, off: f64) -> f64 {
    let own = body.vertex(w).and_then(scx_brep::Vertex::accuracy);
    own.map_or(0.0, |r| r.acc.length().mm()).max(off)
}

/// Whether `on`, whose nearest point of the edge along `curve` over `over` is `foot`, is past an end of that
/// edge by more than `fine`, along the edge. An edge's record says how far it may stand beside its faces and
/// nothing of where it ends: what goes on past the end is a ledge, however wide the record.
fn past_an_end(curve: &Curve, over: Extent1d, (on, foot): (Point3, Point3), fine: f64) -> bool {
    let ends = [
        (over.min(), Approach::Above, -1.0),
        (over.max(), Approach::Below, 1.0),
    ];
    ends.into_iter().any(|(t, side, out)| {
        let jet = curve.jet::<1>(t, side);
        let [along] = jet.d;
        jet.point.distance(foot) <= fine
            && (on - jet.point).dot(along) * out > fine * along.length()
    })
}

/// Whether `on` stands, within `fine` and what the edge there is recorded off its faces, on the line in
/// which the plane through `at` with the normal `out` ends the side `f` of the edge `e` at its vertex `v`:
/// on one of the edges of the side in that plane, one after another round its loop from `v` on. Beside the
/// end face `wall` that is the end face's own edge, and past it the one of a face level with it, the top of
/// the block below. An edge elsewhere, a hole's say, ends no side. The record counts beside the edge alone,
/// never past its end ([`past_an_end`]).
fn on_end(
    body: &Brep,
    (e, v, f, wall): (EdgeId, VertexId, FaceId, FaceId),
    (at, out): (Point3, Vec3),
    (on, fine): (Point3, f64),
    (items, budget): (&mut u64, &mut Budget),
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let (mut last, mut from) = (e, v);
    loop {
        // the one other edge of the side there
        let mut next = None;
        for x in body
            .vertex(from)
            .into_iter()
            .flat_map(scx_brep::Vertex::edges)
        {
            few(1, items, budget, cx)?;
            if x.id() != last && x.fins().any(|u| u.face == f) {
                if next.is_some() {
                    return Ok(false);
                }
                next = Some(x);
            }
        }
        let Some(x) = next else { return Ok(false) };
        let (ends, off) = (x.ends(), off_faces(&x));
        let level = |w: VertexId| {
            let p = body.vertex(w).map(scx_brep::Vertex::point);
            p.is_some_and(|p| (p - at).dot(out).abs() <= fine + end_off(body, w, off))
        };
        let EdgeShape::Curve { curve, interval } = x.shape() else {
            return Ok(false);
        };
        if !ends.into_iter().all(level) {
            return Ok(false);
        }
        let on_wall = x.fins().any(|u| u.face == wall);
        let straight = if on_wall {
            true
        } else if off > fine {
            // a loose edge need not be a line: all of it is level with the plane
            let level = |[lo, hi]: [f64; 2]| lo >= -(fine + off) && hi <= fine + off;
            pay_edge(x, budget, cx.stop)?;
            level(range(x, (at, out), level, budget, cx.stop)?)
        } else {
            let line = curve.line_within_paid(*interval, fine, || few(1, items, budget, cx))?;
            line.is_some()
        };
        if !straight {
            return Ok(false);
        }
        match closest_to_point(body, &[], &[x.id()], on, budget, cx.stop) {
            Ok(Some(c)) if c.distance.mm() <= fine => return Ok(true),
            Ok(Some(c)) if c.distance.mm() <= fine + off => {
                few(2, items, budget, cx)?;
                if !past_an_end(curve, *interval, (on, c.point), fine) {
                    return Ok(true);
                }
            }
            Err(c) if stops(c.kind()) => return Err(stopped(c.kind(), cx)),
            Ok(_) => {}
            Err(_) => return Ok(false),
        }
        let [a, b] = ends;
        from = if a == from { b } else { a };
        last = x.id();
        if from == v || a == b {
            return Ok(false);
        }
    }
}

/// The one edge of the face `f` at the vertex `from` other than `last`, and the face across it.
fn next_round(
    body: &Brep,
    (f, last, from): (FaceId, EdgeId, VertexId),
    (items, budget): (&mut u64, &mut Budget),
    cx: &Cx<'_>,
) -> Result<Option<(EdgeId, FaceId)>, InsertError> {
    let mut next = None;
    for x in body
        .vertex(from)
        .into_iter()
        .flat_map(scx_brep::Vertex::edges)
    {
        few(1, items, budget, cx)?;
        if x.id() == last || !x.fins().any(|u| u.face == f) {
            continue;
        }
        let over = x.fins().map(|u| u.face).find(|g| *g != f);
        if next.is_some() || over.is_none() {
            return Ok(None);
        }
        next = over.map(|g| (x.id(), g));
    }
    Ok(next)
}

/// Whether the side `f` of the pick `e` goes on past the end face `wall` at `v` as the top of what the
/// edge's other end runs into (row `PF12832`): from `v` on, the outline of the side leaves the end face
/// along the very surface that ends the edge at its other end. A post joined to a short plate, its top
/// level with the plate's, stands out so past the plate's end. The blend stops at the post, before it is
/// at the end face there, and what the side has past that face is the post's: no ledge.
fn behind_the_start(
    body: &Brep,
    (e, v, f, wall): (EdgeId, VertexId, FaceId, FaceId),
    forms: &mut Forms,
    (items, budget): (&mut u64, &mut Budget),
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let start = body
        .edge(e)
        .and_then(|x| x.ends().into_iter().find(|w| *w != v));
    let Some(start) = start else {
        return Ok(false);
    };
    let Some((_, ends_it)) = next_round(body, (f, e, start), (items, budget), cx)? else {
        return Ok(false);
    };
    if ends_it == wall {
        return Ok(false);
    }
    let (mut last, mut from) = (e, v);
    let past = loop {
        let Some((x, over)) = next_round(body, (f, last, from), (items, budget), cx)? else {
            return Ok(false);
        };
        if over != wall {
            break over;
        }
        let on = body
            .edge(x)
            .and_then(|x| x.ends().into_iter().find(|w| *w != from));
        let Some(on) = on.filter(|w| *w != v) else {
            return Ok(false);
        };
        (last, from) = (x, on);
    };
    if past == ends_it {
        return Ok(true);
    }
    // cut in two by the plate, the pieces keep the surface they are of
    let of = |g: FaceId| body.face(g).map(Face::surface);
    let (Some(a), Some(b)) = (of(ends_it), of(past)) else {
        return Ok(false);
    };
    let poles = match a {
        Surface::Nurbs(n) => (n.points().nrows() * n.points().ncols()) as u64,
        _ => 1,
    };
    few(poles, items, budget, cx)?;
    if a == b {
        return Ok(true);
    }
    // or, made apart or kept as splines, they are one plane, cylinder or cone
    let (a, b) = (
        forms.quadric(body, ends_it, budget, cx)?,
        forms.quadric(body, past, budget, cx)?,
    );
    let Some((a, b)) = a.zip(b) else {
        return Ok(false);
    };
    // as far as the vertices about them reach
    let mut size = 0.0_f64;
    let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(false);
    };
    for u in [f, ends_it, past]
        .into_iter()
        .filter_map(|g| body.face(g))
        .flat_map(Face::loops)
        .flat_map(scx_brep::Loop::uses)
    {
        few(1, items, budget, cx)?;
        for w in u.edge().ends().into_iter().filter_map(|w| body.vertex(w)) {
            size = size.max(2.0 * w.point().distance(at));
        }
    }
    let tol = body.resolution().zone().mm();
    Ok(size > 0.0 && a.same(&b, tol, size))
}

/// The end `v` of the pick `e` of `ask` between `faces`, on the end face `wall`, where the blend passes
/// it.
fn end(
    body: &Brep,
    ask: &BlendAsk,
    (e, v, faces, wall): (EdgeId, VertexId, [FaceId; 2], FaceId),
    forms: &mut Forms,
    (items, budget): (&mut u64, &mut Budget),
    cx: &mut Cx<'_>,
) -> Result<Read, InsertError> {
    let (Some(edge), Some((at, chord, _))) = (body.edge(e), end_onward(body, e, v)) else {
        return Ok(Read::Ends);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(Read::Ends);
    };
    let tol = cx.doc.resolution().approx().mm();
    let line = curve.line_within_paid(*interval, tol, || few(1, items, budget, cx))?;
    let Some((_, line)) = line else {
        return Ok(Read::Ends);
    };
    let onward = if line.dot(chord) < 0.0 { -line } else { line };
    let Some(Quadric::Plane { origin, normal }) = forms.quadric(body, wall, budget, cx)? else {
        return Ok(Read::Ends);
    };
    // the end face looks away from the edge: one the edge runs into is no end of the part there
    let looks = match crate::cliff::outward_at(body, wall, at) {
        Some(n) => Some(n),
        None => match scx_bodyq::outward_normal_near(body, wall, at, budget, cx.stop) {
            Ok(n) => n,
            Err(x) if stops(x.kind()) => return Err(stopped(x.kind(), cx)),
            Err(_) => None,
        },
    };
    if looks.is_none_or(|n| n.dot(onward) <= FIND) {
        return Ok(Read::Ends);
    }
    for _ in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
        few(1, items, budget, cx)?;
    }
    if crate::narrow_end::runs_past(body, e, v, wall, tol) {
        return Ok(Read::Ends);
    }
    let across = normal.dot(onward);
    let shapes = quadrics(body, faces, forms, budget, cx)?;
    let open = Read::Open(Open {
        edge: e,
        v,
        faces,
        forms: shapes,
        at,
        out: normal * across.signum(),
    });
    let mut sides = Vec::with_capacity(2);
    for (f, q) in faces.into_iter().zip(shapes) {
        let out = match crate::cliff::outward_at(body, f, at) {
            Some(out) => Some(out),
            None => match crate::query::outward(body, e, budget, cx.stop) {
                Ok(n) => n.iter().find(|n| n.0 == f).map(|n| n.1),
                Err(x) if stops(x.kind()) => return Err(stopped(x.kind(), cx)),
                Err(_) => None,
            },
        };
        let (Some(q), Some(out)) = (q, out) else {
            return Ok(open);
        };
        sides.extend(Side::of(&q, onward, at, out));
    }
    let Ok(sides) = <[Side; 2]>::try_from(sides) else {
        return Ok(open);
    };
    let Some(size) = Feet::of(ask, e, faces, &sides) else {
        return Ok(open);
    };
    let Some(about) = about(&sides, onward, size, Bend::Convex) else {
        return Ok(open);
    };
    let reach = about.iter().map(|c| c.length()).fold(0.0, f64::max);
    let ball = match ask.size {
        Size::Radius(_) if ask.section == Section::Circle => {
            stands_off(&sides, onward, [size.1; 2], Bend::Convex).map(|c| (c, size.1))
        }
        _ => None,
    };
    let near = allowance(body, at, reach, cx);
    let fine = resolved(body, at, reach, cx);
    // the feet: each side's last corner
    let first = if matches!(sides[0], Side::Arc(..)) {
        2
    } else {
        1
    };
    let feet = [about.get(first), about.last()];
    let (mut passes, mut off, mut untold) = (0, false, false);
    // whether an edge of the end face beside a side is loose and no line, and the foot past the end face
    let (mut bowed, mut over) = (false, None);
    for (f, foot) in faces.into_iter().zip(feet) {
        let Some(foot) = foot else { return Ok(open) };
        let on = at + *foot + onward * ((origin - at - *foot).dot(normal) / across);
        // on the end face's own straight edge along the side, as at an end no wider than the face
        let mut ends_there = false;
        let about = body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges);
        for x in about {
            few(1, items, budget, cx)?;
            let along = |g: FaceId| x.fins().any(|u| u.face == g);
            let EdgeShape::Curve { curve, interval } = x.shape() else {
                continue;
            };
            if x.id() == e || !along(f) || !along(wall) {
                continue;
            }
            let way = curve.line_within_paid(*interval, tol, || few(1, items, budget, cx))?;
            let Some((_, way)) = way else {
                bowed |= off_faces(&x) > fine;
                continue;
            };
            let [a, b] = x
                .ends()
                .map(|w| body.vertex(w).map(scx_brep::Vertex::point));
            if let (Some(a), Some(b)) = (a, b) {
                let t = (on - a)
                    .dot(way)
                    .clamp((b - a).dot(way).min(0.0), (b - a).dot(way).max(0.0));
                ends_there |= (a + way * t).distance(on) <= fine;
            }
        }
        if ends_there {
            continue;
        }
        let told = stands(body, f, on, fine, budget, cx.stop);
        let told = told.map_err(|kind| stopped(kind, cx))?;
        // where an edge of the side is loose, a foot on the end of the side may stand a little off it
        let mut loose = false;
        if matches!(told, Stands::In | Stands::Out) {
            for u in body.face(f).into_iter().flat_map(Face::loops) {
                for u in u.uses() {
                    few(1, items, budget, cx)?;
                    loose |= off_faces(&u.edge()) > fine;
                }
            }
        }
        let on_its_end = match told {
            Stands::Unread => false,
            Stands::In | Stands::Out if !loose => false,
            _ => {
                let plane = (at, normal * across.signum());
                let side = (e, v, f, wall);
                on_end(body, side, plane, (on, fine), (items, budget), cx)?
            }
        };
        match told {
            _ if on_its_end => {}
            Stands::In => {
                passes += 1;
                over = Some((f, on));
            }
            Stands::Out => off = true,
            Stands::Rim | Stands::Unread => untold = true,
        }
    }
    if passes == 0 && !untold {
        return Ok(Read::Ends);
    }
    match character(body, e, size.1, budget, cx.stop) {
        Ok(Character::Sharp(Bend::Convex)) => {}
        Err(x) if stops(x.kind()) => return Err(InsertError::Plan(x)),
        // no convex edge: another rule's
        Ok(_) => return Ok(Read::Ends),
        // not told, which is no end either
        Err(_) => return Ok(open),
    }
    // past the end face on both sides the ordinary blend is refused and names the size that fits; a
    // blend wider than one of its sides stands on another face there; and a foot not told to stand on the
    // end of its side licenses neither answer
    if passes == 2 || off || untold {
        return Ok(open);
    }
    if let Some((f, _)) = over
        && behind_the_start(body, (e, v, f, wall), forms, (items, budget), cx)?
    {
        return Ok(open);
    }
    if carries_on(body, (e, v, faces), wall, budget, cx)? {
        return Ok(Read::Ends);
    }
    // no notch is cut along an edge of the end face that is loose and no line: the ordinary blend is made
    // there and held. Not where the ledge is so short that all of it lies between the side's rim and a
    // section that leaves it tangent, no wider than the resolution: the ordinary blend's edges overlap there
    if bowed && let Some((f, on)) = over {
        let short = (2.0 * reach.max(size.1.abs()) * fine).sqrt();
        let told = stands(body, f, on, fine + short, budget, cx.stop);
        if told.map_err(|kind| stopped(kind, cx))? == Stands::In {
            return Ok(open);
        }
    }
    Ok(Read::Passes(Box::new(LoneEnd {
        edge: e,
        next: None,
        level: false,
        v,
        wall,
        // the notch is a quarter of this thick, half the section
        gap: 2.0 * reach,
        at,
        onward,
        plane: (at, normal * across.signum()),
        about,
        ball,
        far: f64::INFINITY,
        sides,
        bend: Bend::Convex,
        size,
        fill: false,
        near,
        fine,
    })))
}

#[cfg(test)]
mod tests;
