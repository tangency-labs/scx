// Written for solidcorex. Apache-2.0.
//! A convex blend that runs into a wall standing on a NURBS face beside its edge, all of it on
//! the faces' own nets: no face is read as a plane or a cylinder (#1085).
//!
//! A hole's rim on a floor beside a wall: the floor between the rim and the wall's foot is
//! narrower than the blend, or narrows to a point where the rim touches the foot. The blend users
//! draw is the hole's as the part would have it without the wall, kept at its size and cut off by
//! the wall carried on through the floor ([`crate::round_into_wall`], which builds it from the
//! floor's plane and the wall's ruling). Here, on nets:
//!
//! 1. the floor's net is carried on past its face and the part split by it ([`split`]): what is
//!    under it is the part without the wall;
//! 2. the edges, found again there, are blended as asked, and what the blend took is that part
//!    less the blended one. Where a wall's foot only touches the edges, the blend's face ends there
//!    ([`BlendOptions`]): the wall takes the whole of its width, and the face runs on over the seams
//!    of the faces it is between, as it does where they lie elsewhere;
//! 3. what it took is split by each near wall's net carried on through the floor, and the piece in
//!    front of the wall kept;
//! 4. that piece is taken from the part itself, each of those walls on its net carried on, so the
//!    wall's face grows down to the blend and no edge is left at its foot.
//!
//! Where much of the part lies far from the edges and the blend's own numbers say how far it reaches
//! ([`reach_is_known`]), 1 and 2 are tried on the piece of the part in a box round the edges first
//! ([`near_picks`]). That saves work and decides nothing: a blend that is refused there, or comes near
//! where the piece was cut out, is made on the whole part ([`on_piece`]). 3 and 4 and the checks read
//! what it took and the part itself.
//!
//! A hole that touches two walls parts its floor in two faces. Those the same net carries, at the same
//! parameters, are carried on as one ([`on_one_net`]), and their walls are all cut with.
//!
//! Nothing but what the blend took in front of the walls leaves the part, so what stands behind
//! a wall or on the floor is the part's, untouched. **Checked** at the end ([`Taken::holds`]): every
//! face the cut made is the blend's or lies on a wall carried on, every new edge is the blend's or
//! such a wall's, and such a wall meets the floor only where it stood on it. A blend that ran on under
//! a wall not carried on, or a wall carried on past the end of its foot, leaves a face of the floor's
//! or a step in the floor; it is not built here and the refusal stands.
//!
//! A foot that runs along all of the edge is kept unless rolling past is asked ([`EdgeOverflow`]):
//! the blend ends on it, which is not built here ([`rests_on_floor`]).
//!
//! Tried after the blend's refusal and after [`crate::round_into_wall`], where the faces are nets
//! ([`Route`]). Its steps are a split, a blend and Booleans as any others: they owe what they owe
//! themselves. All of them, and every read between, are on what the call's budget has left.

use std::borrow::Borrow;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;
use std::sync::Arc;

use scx_base::union_find::Sets;
use scx_boolean::{BooleanOp, NoItems, Sides, Tool, boolean, split};
use scx_brep::op::{Cx, Done, Report, settle};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, FaceSide, KeptIndex, Operand, Origin,
    VertexId,
};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::balance::{noted, on_balance};
use crate::carry_on::{concave_edge, failed, own_by, stopped, stops};
use crate::insert::{Blended, InsertError, MadeFace, RunOutWhy};
use crate::past_opening::{
    edge_ends_along, edge_middle_along, edges_beside, edges_through, faces_of,
};
use crate::plan::Character;
use crate::round_into_wall::{Pick, carried_by, followed_by, joined_by, picks_by, vertex_near};
use crate::wedge::{narrowest_wedge, widest_wedge};
use crate::{BlendAsk, BlendOptions, Chamfer, EdgeOverflow, NetGoal, Size};

/// Why the blend is built here.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Route {
    /// It was judged into a wall's foot, which is cut off by the wall.
    Chosen,
    /// It was refused, and no route the pin has built it: a retry of scx's own, each face made
    /// owing [`Owed::ScxRetry`] (row PF12754).
    ScxRetry,
}

/// How far past the picked edges' boxes, in blend sizes, the piece of the part goes that the blend is
/// tried on first ([`near_picks`]).
const ROUND_PICKS: f64 = 4.0;

/// How far from the edges, in blend sizes, the blend may reach by its own numbers for that
/// ([`reach_is_known`]).
const REACH_KNOWN: f64 = 3.0;

/// How far off the ends of that piece, in blend sizes, what the blend took and its faces have to stay.
/// Where the picks have unlike sizes that is this many of the smallest at the least: the boxes round
/// them are joined.
const OFF_ENDS: f64 = 0.5;

/// How near the narrowest and the widest wedge along a pick are read, in their cosines.
const WEDGE_GAP: f64 = 0.05;

/// The faces a part may have past that box and still be worked on whole: the cut would cost more
/// than it saves.
const FAR_FACES: usize = 32;

/// A NURBS face beside picked edges, and what stands on it.
struct Floor {
    face: FaceId,
    /// The side of its surface the part's material is on.
    under: FaceSide,
    /// Its concave edges that are not picked, each with the NURBS face it is the foot of.
    walls: Vec<(EdgeId, FaceId)>,
}

/// What the blend takes from the part ([`taken`]).
struct Taken {
    body: Brep,
    /// The blend's faces on it, each for the edge of the part it is of.
    made: Vec<MadeFace>,
    /// Its faces on the walls carried on.
    cuts: Vec<FaceId>,
    /// The walls carried on, each with its net.
    walls: Vec<(FaceId, Surface)>,
    /// The part's faces on the floor's net carried on.
    floor: Vec<FaceId>,
}

/// The blend of `asks` on `body`, refused as running into a wall, built on the nets of the floor
/// beside its edges and of the walls on it (the module docs). `None`, the refusal standing, where
/// an edge is not convex, no NURBS wall stands on a NURBS face beside them near enough, a step
/// gives nothing, or the result is not proved the blend cut off by the walls.
///
/// # Errors
///
/// A spent budget, counted from the scratch's count `since`, a stop, or a step's defect
/// ([`InsertError::RunOutDefect`]).
// perf: only where a blend was refused into a wall and no route on planes took it: two splits, two
// Booleans and the blend on the part without the walls, all on what the refused blend left. In a part
// of many faces the first split, one Boolean and the blend are tried on a piece of it before, and made
// again on the whole part where that gives nothing ([`on_piece`])
pub(crate) fn blend_beside_net_walls(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    route: Route,
    since: u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let mark = cx.scratch.owed_mark();
    let left = &mut cx.budget();
    left.record(cx.scratch.charged().saturating_sub(since));
    let Some(each) = picks_by(asks, |n| pay(n, left, cx))? else {
        return Ok(None);
    };
    pay(body.faces().len() + body.edges().len(), left, cx)?;
    let floors = floors(body, &each, left, cx)?;
    if floors.is_empty() {
        return Ok(None);
    }
    for p in &each {
        if bends_in(body, p.edge, p.reach, left, cx)? != Some(false) {
            return Ok(None);
        }
    }
    for floor in &floors {
        let made = blend_on((floor, &floors), body, (asks, opts), &each, left, cx)?;
        if let Some((mut out, changes, made)) = made {
            if route == Route::ScxRetry {
                for m in &made {
                    (cx.scratch).owe(Owed::ScxRetry, Some(Entity::Face(m.face)));
                }
            }
            let warnings = settle(&mut out, cx.scratch, mark);
            // (what was given up on the way with it: no other report carries that)
            let report = Report::new(warnings, Vec::new(), Vec::new(), left.used());
            let done = Done::new(out, changes, report);
            return Ok(Some(Blended::new(done, made, Vec::new())));
        }
        // (what a floor that gave nothing noted goes with it)
        cx.scratch.take_owed(mark);
    }
    Ok(None)
}

/// Charges `work`, the entities about to be read, and looks at the stop.
///
/// # Errors
///
/// A spent budget or a stop.
fn pay(work: usize, left: &mut Budget, cx: &mut Cx<'_>) -> Result<(), InsertError> {
    cx.scratch.note_charged(work as u64);
    left.charge(work as u64)?;
    Ok(cx.stop.check()?)
}

/// What a step of the blend at the pick `at` gave, `None` where it does not take the geometry.
///
/// # Errors
///
/// A spent budget, a stop, or its defect.
fn step<T>(
    made: Result<T, impl Into<RunOutWhy>>,
    at: EdgeId,
    cx: &Cx<'_>,
) -> Result<Option<T>, InsertError> {
    match made {
        Ok(made) => Ok(Some(made)),
        Err(e) => failed(e, at, cx).map(|()| None),
    }
}

/// `a` with `b` by `how`, a [`step`] on the balance `left`.
///
/// # Errors
///
/// As there.
fn op(
    (a, b, how): (&Brep, &Brep, BooleanOp),
    at: EdgeId,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<NoItems>>, InsertError> {
    let work = |r: &Result<Done<NoItems>, _>| r.as_ref().map_or(0, |d| d.report.work);
    let made = on_balance(left, cx, |cx| boolean(a, b, how, cx), work)?;
    #[cfg(test)]
    let made = tests::injected(made, tests::At::Subtract, cx.stop);
    step(made, at, cx)
}

/// [`blend_beside_net_walls`] on the first of `floor`, one of them all: the body, what changed and
/// the blend's faces.
///
/// # Errors
///
/// As there.
fn blend_on(
    floor: (&Floor, &[Floor]),
    body: &Brep,
    (asks, opts): (&[BlendAsk], &BlendOptions),
    each: &[Pick],
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Changes, Vec<MadeFace>)>, InsertError> {
    let Some(first) = each.first().map(|p| p.edge) else {
        return Ok(None);
    };
    let Some(taken) = taken(body, asks, opts, each, floor, left, cx)? else {
        return Ok(None);
    };
    pay(body.faces().len() + body.edges().len(), left, cx)?;
    let Some(part) = on_surfaces(body, &taken.walls, cx) else {
        return Ok(None);
    };
    let cut = crate::set_aside::cut_of(&part, &|e| e == first, &taken.body, left, cx);
    #[cfg(test)]
    let cut = tests::injected(cut, tests::At::Cut, cx.stop);
    let Some(cut) = step(cut, first, cx)?.flatten() else {
        return Ok(None);
    };
    let solids = crate::crease::solids(&cut.body);
    let made = joined_by(&taken.made, &cut.changes, &cut.body, |n| pay(n, left, cx))?;
    let blended: BTreeSet<EdgeId> = made.iter().map(|m| m.edge).collect();
    if solids == 0
        || solids > crate::crease::solids(body)
        || !each.iter().all(|p| blended.contains(&p.edge))
    {
        return Ok(None);
    }
    let after = After {
        faces: (cut.changes.faces).kept_index(|n| pay(n, left, cx))?,
        edges: (cut.changes.edges).kept_index(|n| pay(n, left, cx))?,
        body: &cut.body,
        changes: &cut.changes,
        made: &made,
    };
    let Some(smooth) = run_out_on(body, asks, each, &taken, left, cx)? else {
        return Ok(None);
    };
    if !taken.holds(body, &after, &smooth, left, cx)? {
        return Ok(None);
    }
    if keeps_feet(opts) {
        let floor: BTreeSet<FaceId> = after.of(&taken.floor).collect();
        // (the walk below reads no more than this one)
        edges_of(&cut.body, made.iter().map(|m| m.face), left, cx)?;
        if !rests_on_floor(body, each, (&cut.body, &made), &floor) {
            return Ok(None);
        }
    }
    drop(after);
    let changes = own_by(cut.changes, &made, |n| pay(n, left, cx))?;
    Ok(Some((cut.body, changes, made)))
}

/// The edges the `faces` have uses of, one for each use, each paid for before it is read.
///
/// # Errors
///
/// A spent budget or a stop.
fn edges_of(
    body: &Brep,
    faces: impl IntoIterator<Item = FaceId>,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<EdgeId>, InsertError> {
    let mut out = Vec::new();
    for f in faces {
        pay(1, left, cx)?;
        for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
            pay(1, left, cx)?;
            out.push(u.edge().id());
        }
    }
    Ok(out)
}

/// The faces of `body` that a blend of a section which leaves its supports tangent may run out on,
/// but for the floor and the walls of `taken`: the other face of each such pick, and from there every
/// face over a smooth edge that near a pick, as a floor's feet are read ([`floors`]). A drawn line
/// parts such a face in two, and the blend may run out on either. An edge that does not read is
/// taken as smooth, and one without a box as near. None for a chamfer, which meets its supports at an
/// angle. `None` where such a pick has no box: nothing then says what is near it.
///
/// # Errors
///
/// A spent budget, a stop or a read's defect.
fn run_out_on(
    body: &Brep,
    asks: &[BlendAsk],
    each: &[Pick],
    taken: &Taken,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<BTreeSet<FaceId>>, InsertError> {
    let not: BTreeSet<FaceId> = (taken.walls.iter().map(|(w, _)| *w))
        .chain(taken.floor.iter().copied())
        .collect();
    let (mut out, mut next) = (BTreeSet::new(), Vec::new());
    let mut near: Vec<(Extent3d, f64)> = Vec::new();
    for p in each {
        pay(1, left, cx)?;
        if (asks.get(p.ask)).is_some_and(|a| matches!(a.section, Section::Chord)) {
            continue;
        }
        let Some(held) = edge_box(body, p.edge, left, cx)? else {
            return Ok(None);
        };
        near.push((held, p.reach));
        for f in faces_of(body, p.edge) {
            if !not.contains(&f) && out.insert(f) {
                next.push(f);
            }
        }
    }
    let size = near.iter().map(|(_, reach)| *reach).fold(0.0, f64::max);
    let mut seen: BTreeSet<EdgeId> = each.iter().map(|p| p.edge).collect();
    while let Some(f) = next.pop() {
        for e in edges_of(body, [f], left, cx)? {
            if !seen.insert(e) {
                continue;
            }
            let on: Vec<FaceId> = (faces_of(body, e).into_iter())
                .filter(|g| !not.contains(g) && !out.contains(g))
                .collect();
            if on.is_empty() {
                continue;
            }
            pay(near.len(), left, cx)?;
            let held = edge_box(body, e, left, cx)?;
            let is_near = |(pick, reach): &(Extent3d, f64)| {
                held.is_none_or(|held| pick.min_distance_squared(&held) <= 4.0 * reach * reach)
            };
            if !near.iter().any(is_near) {
                continue;
            }
            let read = noted(left, cx, |b, cx| {
                crate::plan::character(body, e, size, b, cx.stop)
            });
            match read {
                Ok(Character::Sharp(_)) => continue,
                Err(cause) if stops(cause.kind()) || cause.kind() == ErrorKind::Defect => {
                    return Err(InsertError::Plan(cause));
                }
                Ok(Character::Smooth) | Err(_) => {}
            }
            out.extend(on.iter().copied());
            next.extend(on);
        }
    }
    Ok(Some(out))
}

/// Whether a wall's foot that runs along all of an edge is kept, the blend ending on it
/// ([`EdgeOverflow`]).
fn keeps_feet(opts: &BlendOptions) -> bool {
    !matches!(
        opts.edge_overflow,
        EdgeOverflow::RollPast | EdgeOverflow::NoFarEdge
    )
}

/// Whether the blend `made` on `out` comes to rest on the `floor` somewhere along each run of
/// picked edges of `body` that share vertices. One that does not has a foot beside it all along: a
/// blend that keeps its feet ends there, and is not this one, cut off behind them.
fn rests_on_floor(
    body: &Brep,
    each: &[Pick],
    (out, made): (&Brep, &[MadeFace]),
    floor: &BTreeSet<FaceId>,
) -> bool {
    let mut runs = Sets::default();
    for [a, b] in each.iter().filter_map(|p| Some(body.edge(p.edge)?.ends())) {
        runs.add(a);
        runs.join(a, b);
    }
    let run = |e: EdgeId| body.edge(e).map(|e| runs.root(e.ends()[0]));
    let rests = |m: &&MadeFace| {
        out.face(m.face).is_some_and(|f| {
            f.uses()
                .flat_map(|u| faces_of(out, u.edge().id()))
                .any(|g| floor.contains(&g))
        })
    };
    let rest: BTreeSet<_> = (made.iter().filter(rests))
        .filter_map(|m| run(m.edge))
        .collect();
    each.iter()
        .all(|p| run(p.edge).is_some_and(|r| rest.contains(&r)))
}

/// [`concave_edge`], its work noted.
///
/// # Errors
///
/// A spent budget or a stop.
fn bends_in(
    body: &Brep,
    e: EdgeId,
    size: f64,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<bool>, InsertError> {
    noted(left, cx, |b, cx| concave_edge(body, e, size, b, cx))
}

/// The NURBS faces beside the edges of `each` with a wall's foot near those edges, the nearest
/// first (equally near ones in the order of the faces, whatever the order of the picks): the side
/// of a hole or a pocket is one too, its own floor or its next side the wall, and gives nothing.
/// Only a foot whose box is within the blend's own box of the edge's counts: twice its size, which
/// holds a contact line at an edge of 53 degrees or more, as [`crate::round_into_wall::REACH`] says.
///
/// # Errors
///
/// A spent budget or a stop.
fn floors(
    body: &Brep,
    each: &[Pick],
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<Floor>, InsertError> {
    let mut found: Vec<(f64, Floor)> = Vec::new();
    let size = each.iter().map(|p| p.reach).fold(0.0, f64::max);
    let picked: BTreeSet<EdgeId> = each.iter().map(|p| p.edge).collect();
    // each side of a pick, with the boxes of the picks beside it and how far each's own box goes
    let mut sides: BTreeMap<FaceId, Vec<(Extent3d, f64)>> = BTreeMap::new();
    for p in each {
        let Some(held) = edge_box(body, p.edge, left, cx)? else {
            continue;
        };
        for f in faces_of(body, p.edge) {
            sides.entry(f).or_default().push((held, p.reach));
        }
    }
    for (face, on) in sides {
        let Some(f) = body.face(face) else { continue };
        if !matches!(f.surface(), Surface::Nurbs(_)) {
            continue;
        }
        let Some(under) = material(body, face) else {
            continue;
        };
        let feet: BTreeSet<EdgeId> = f.uses().map(|u| u.edge().id()).collect();
        // perf: each edge of the face against each pick beside it, boxes alone
        pay(feet.len() * on.len(), left, cx)?;
        let (mut walls, mut near) = (Vec::new(), f64::INFINITY);
        for g in feet.into_iter().filter(|g| !picked.contains(g)) {
            let Some(held) = edge_box(body, g, left, cx)? else {
                continue;
            };
            let Some(gap) = (on.iter())
                .map(|(pick, reach)| (pick.min_distance_squared(&held), 4.0 * reach * reach))
                .filter_map(|(gap, most)| (gap <= most).then_some(gap))
                .reduce(f64::min)
            else {
                continue;
            };
            let beside = faces_of(body, g);
            let mut others = beside.into_iter().filter(|w| *w != face);
            let (Some(wall), None) = (others.next(), others.next()) else {
                continue;
            };
            let is_net = |w: &scx_brep::Face<'_>| matches!(w.surface(), Surface::Nurbs(_));
            if !body.face(wall).as_ref().is_some_and(is_net)
                || bends_in(body, g, size, left, cx)? != Some(true)
            {
                continue;
            }
            walls.push((g, wall));
            near = near.min(gap);
        }
        if !walls.is_empty() {
            found.push((near, Floor { face, under, walls }));
        }
    }
    found.sort_by(|(a, _), (b, _)| a.total_cmp(b));
    Ok(found.into_iter().map(|(_, floor)| floor).collect())
}

/// What the blend takes from the part under `floor`, one of `floors`, in front of its walls and of
/// those of the others that are parts of it (the module docs, 1 to 3). `None` where a step gives
/// nothing.
///
/// # Errors
///
/// A spent budget, a stop or a step's defect.
fn taken(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    each: &[Pick],
    (floor, floors): (&Floor, &[Floor]),
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Taken>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let Some(first) = each.first().map(|p| p.edge) else {
        return Ok(None);
    };
    let whole = |b: &Brep| b.faces().len() + b.edges().len();
    pay(whole(body), left, cx)?;
    // the picks' own solids alone, their ids kept: another, however far off, has no say in how far
    // the floor is carried on, nor in what is cut
    let asked: BTreeSet<EdgeId> = each.iter().map(|p| p.edge).collect();
    let others = crate::set_aside::unpicked(body, &|e| asked.contains(&e));
    let parted;
    let body = if others.is_empty() {
        body
    } else {
        pay(whole(body), left, cx)?;
        let kept: Vec<_> = body.lumps().filter(|r| !others.contains(r)).collect();
        let Ok((alone, _)) = body.part(&kept, cx.doc) else {
            return Ok(None);
        };
        parted = alone;
        &parted
    };
    body.read_boxes_by(|n| pay(n, left, cx))?;
    let Some(all) = body.bounding_box() else {
        return Ok(None);
    };
    // the nets read below: each at most twice, and the floor's and the walls' own carried on
    let poles = |f: scx_brep::Face<'_>| match f.surface() {
        Surface::Nurbs(n) => n.points().nrows() * n.points().ncols(),
        _ => 1,
    };
    pay(2 * body.faces().map(poles).sum::<usize>(), left, cx)?;
    // the part without the walls: under the floor's net carried on past all of it
    let Some(net) = carried_on(body, floor.face, all.size().length(), tol) else {
        return Ok(None);
    };
    // a hole that touches two walls parts the floor between them, each part maybe on its own net
    let parts = on_one_net(body, &net, floor.under, tol);
    let on: Vec<(FaceId, Surface)> = parts.iter().map(|f| (*f, net.clone())).collect();
    pay(whole(body), left, cx)?;
    let Some(part) = on_surfaces(body, &on, cx) else {
        return Ok(None);
    };
    let walls: Vec<(EdgeId, FaceId)> = core::iter::once(floor)
        .chain(
            floors
                .iter()
                .filter(|x| x.face != floor.face && parts.contains(&x.face)),
        )
        .flat_map(|x| x.walls.iter().copied())
        .collect();
    let on = (&net, floor.under);
    let mut found = on_piece((body, &part), on, (asks, opts, each), &walls, left, cx)?;
    if found.is_none() {
        let whole = From {
            body: &part,
            changes: None,
            within: None,
        };
        found = blended_under((body, whole), on, (asks, opts, each), &walls, left, cx)?;
    }
    let Some((took, made)) = found else {
        return Ok(None);
    };
    let mut out = Taken {
        body: took,
        made,
        cuts: Vec::new(),
        walls: Vec::new(),
        floor: parts,
    };
    let mut cut_by = BTreeSet::new();
    for (foot, wall) in walls {
        if cut_by.contains(&wall) {
            continue;
        }
        out.body.read_boxes_by(|n| pay(n, left, cx))?;
        let at = edge_box(body, foot, left, cx)?;
        let (Some(held), Some(at)) = (out.body.bounding_box(), at) else {
            return Ok(None);
        };
        if scx_num::certified::above(held.min_distance_squared(&at), tol * tol) {
            continue;
        }
        // (the foot is in the box, so the net carried on by its size passes all of it)
        let both = held.union(at);
        let reach = both.size().length();
        let (Some(net), Some(behind)) = (carried_on(body, wall, reach, tol), material(body, wall))
        else {
            return Ok(None);
        };
        let Some(front) = side_of(&out.body, (&net, behind.other()), first, left, cx)? else {
            return Ok(None);
        };
        out.made = followed_by(&out.made, &front.changes, &front.body, |n| pay(n, left, cx))?;
        let faces = (front.changes.faces).kept_index(|n| pay(n, left, cx))?;
        let mut cuts: Vec<FaceId> = out.cuts.iter().flat_map(|c| faces.of(*c)).collect();
        cuts.extend(front.by.iter().copied());
        cuts.retain(|c| front.body.face(*c).is_some());
        out.cuts = cuts;
        cut_by.insert(wall);
        out.walls.push((wall, net));
        out.body = front.body;
    }
    Ok((!out.walls.is_empty()).then_some(out))
}

/// What the blend is tried on: the part `body`, or the piece of it round the picks.
struct From<'a> {
    body: &'a Brep,
    /// What cutting the piece out changed.
    changes: Option<Changes>,
    /// The box that the blend's faces and what it takes have to lie in, clear of where the piece was
    /// cut out.
    within: Option<Extent3d>,
}

/// [`blended_under`] on the piece of `part` round the picks ([`near_picks`]). `None`, with what was
/// noted on the way given up, where there is no such piece or it does not show the blend clear of its
/// own ends: `part` is then worked on whole. So a refusal or a defect on the piece is never an answer.
///
/// What is built clear of them is the blend of `part`: what it takes and its faces lie where the piece
/// is the part, and nothing it took is off a face the cut made.
///
/// # Errors
///
/// A spent budget or a stop.
fn on_piece(
    (body, part): (&Brep, &Brep),
    on: (&Surface, FaceSide),
    asked: (&[BlendAsk], &BlendOptions, &[Pick]),
    walls: &[(EdgeId, FaceId)],
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Vec<MadeFace>)>, InsertError> {
    let mark = cx.scratch.owed_mark();
    let mut on_it = |cx: &mut Cx<'_>| {
        let Some((piece, changes, within)) = near_picks(body, part, asked, left, cx)? else {
            return Ok(None);
        };
        let from = From {
            body: &piece,
            changes: Some(changes),
            within: Some(within),
        };
        blended_under((body, from), on, asked, walls, left, cx)
    };
    match on_it(cx) {
        Ok(Some(found)) => return Ok(Some(found)),
        // (one that met a limit of its own, with units left on the call's balance, is a refusal too)
        Err(e) if stops(e.kind()) => pay(0, left, cx)?,
        Ok(None) | Err(_) => {}
    }
    cx.scratch.take_owed(mark);
    Ok(None)
}

/// What the blend takes `from` the part under the floor's net `on`, without its walls (the module docs,
/// 1 and 2), and its faces on that, each for the edge of `body` it is of. `None` where a step gives
/// nothing, or where a piece's blend is not clear of the piece's own ends ([`From::within`]).
///
/// # Errors
///
/// As [`taken`].
fn blended_under(
    (body, from): (&Brep, From<'_>),
    on: (&Surface, FaceSide),
    (asks, opts, each): (&[BlendAsk], &BlendOptions, &[Pick]),
    walls: &[(EdgeId, FaceId)],
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Vec<MadeFace>)>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let Some(first) = each.first().map(|p| p.edge) else {
        return Ok(None);
    };
    let Some(mut low) = side_of(from.body, on, first, left, cx)? else {
        return Ok(None);
    };
    if let Some(cut) = from.changes {
        low.changes = cut.then_by(low.changes, &low.body, |o| o, |n| pay(n, left, cx))?;
    }
    let picked: BTreeSet<VertexId> = (each.iter().filter_map(|p| body.edge(p.edge)))
        .flat_map(scx_brep::Edge::ends)
        .collect();
    let low = low.one_face_across(&picked, left, cx)?;
    let beside = on_balance(left, cx, |cx| edges_beside(&low.body, cx), |_| 0)?
        .map_err(|e| stopped(e.kind(), cx))?;
    let mut found = Vec::with_capacity(each.len());
    for p in each {
        let Some(mid) = edge_middle_along(body, p.edge) else {
            return Ok(None);
        };
        let through = |cx: &mut Cx<'_>| edges_through(&low.body, &beside, mid, tol, None, cx);
        let through = on_balance(left, cx, through, |_| 0)?;
        match through.map_err(|e| {
            if stops(e.kind()) {
                stopped(e.kind(), cx)
            } else {
                e
            }
        })? {
            Some(e) if !e.is_empty() => found.push(e),
            _ => return Ok(None),
        }
    }
    // (a pick the split left in pieces that did not join is blended in all of them, issue 4101)
    let picks: Vec<EdgeId> = each.iter().map(|p| p.edge).collect();
    let all = noted(left, cx, |left, cx| {
        let now = &low.body;
        crate::pick_pieces::all_pieces(body, now, &low.changes, &picks, &mut found, left, cx)
    })?;
    if !all {
        return Ok(None);
    }
    let on = carried_by(
        (body, &low.body, &low.changes),
        (asks, opts),
        (each, &found),
        tol,
        |n| pay(n, left, cx),
    )?;
    let Some((moved, mut moved_opts)) = on else {
        return Ok(None);
    };
    // where a wall's foot ends on the edges it only touches them, and cuts the blend off to nothing
    let feet = walls.iter().filter_map(|&(foot, _)| body.edge(foot));
    let touches: BTreeSet<VertexId> = (feet.flat_map(scx_brep::Edge::ends))
        .filter(|v| picked.contains(v))
        .collect();
    pay(
        walls.len() + touches.len() * low.body.vertices().len(),
        left,
        cx,
    )?;
    moved_opts.pinched = (touches.into_iter())
        .filter_map(|v| vertex_near(&low.body, body.vertex(v)?.point(), tol))
        .collect();
    // a net within the tolerance stands to one side of the blend all round: a chamfer of 4 on a rim of
    // radius 5 then takes up to 1.6e-4 too much, a tenth of the tolerance 2.5e-5
    if asks.iter().all(|a| matches!(a.section, Section::Chord)) {
        moved_opts.net_goal = NetGoal::Tenth;
    }
    let earlier = crate::plan::Earlier::default();
    let blend =
        |cx: &mut Cx<'_>| crate::insert::blend_seams(&low.body, &moved, &moved_opts, earlier, cx);
    let done = on_balance(left, cx, blend, |r| {
        r.as_ref().map_or(0, |d| d.done.report.work)
    })?;
    #[cfg(test)]
    let done = tests::injected(done, tests::At::Blend, cx.stop);
    // (its defect is the blend's answer, as a step's: the refusal at the wall would hide it)
    let done = done.map_err(|e| RunOutWhy::Blend(Box::new(e)));
    let Some(done) = step(done, first, cx)? else {
        return Ok(None);
    };
    let less = (&low.body, &done.done.body, BooleanOp::Subtract);
    let Some(less) = op(less, first, left, cx)? else {
        return Ok(None);
    };
    if let Some(within) = from.within {
        // (the body's box holds each of its faces, and is none for a body without any)
        less.body.read_boxes_by(|n| pay(n, left, cx))?;
        done.done.body.read_boxes_by(|n| pay(n, left, cx))?;
        let clear = |held: Option<Extent3d>| held.is_some_and(|b| b.is_contained_by(&within, 0.0));
        let blended = |m: &MadeFace| {
            clear(
                done.done
                    .body
                    .face(m.face)
                    .and_then(scx_brep::Face::bounding_box),
            )
        };
        pay(done.made.len(), left, cx)?;
        if !clear(less.body.bounding_box()) || !done.made.iter().all(blended) {
            return Ok(None);
        }
    }
    // the blend's faces on what it took, each for the part's own edge
    let mut made = Vec::new();
    let of: BTreeMap<EdgeId, &Pick> = (each.iter().zip(&found).rev())
        .flat_map(|(p, now)| now.iter().map(move |e| (*e, p)))
        .collect();
    for m in joined_by(&done.made, &less.changes, &less.body, |n| pay(n, left, cx))? {
        let Some(p) = of.get(&m.edge) else {
            return Ok(None);
        };
        made.push(MadeFace {
            edge: p.edge,
            ask: p.ask,
            ..m
        });
    }
    Ok(Some((less.body, made)))
}

/// The part once what the blend took is cut from it.
struct After<'a> {
    body: &'a Brep,
    changes: &'a Changes,
    /// The blend's faces.
    made: &'a [MadeFace],
    /// Where each face and edge of the part went.
    faces: KeptIndex<FaceId>,
    edges: KeptIndex<EdgeId>,
}

impl After<'_> {
    /// Where the faces `of` the part went.
    fn of(
        &self,
        of: impl IntoIterator<Item = impl Borrow<FaceId>>,
    ) -> impl Iterator<Item = FaceId> {
        (of.into_iter()).flat_map(|f| self.faces.of(*f.borrow()))
    }
}

/// Whether two of the faces `beside` an edge are one of `walls` and one of `other`.
fn parts(beside: &[FaceId], walls: &BTreeSet<FaceId>, other: &BTreeSet<FaceId>) -> bool {
    let has = |of: &BTreeSet<FaceId>| beside.iter().any(|f| of.contains(f));
    has(walls) && has(other)
}

impl Taken {
    /// Whether `after`, the part `body` less this, is the blend cut off by the walls and nothing
    /// else: every face that came of this is one of the blend's or on a wall carried on, every edge
    /// the cut made is on an old one or has such a face beside it, and a wall carried on meets the
    /// floor only along an edge at which it stood on the floor before. That is asked of every edge of
    /// such a wall, an old one too: a wall that comes down on a line drawn on the floor leaves its step
    /// at that line.
    /// (A wall that leans away from the edge comes back under it, and ends below on the edge's
    /// other face.)
    ///
    /// Nor may a wall end so on a face of `smooth`, one a blend runs out tangent on ([`run_out_on`]):
    /// the wall, the blend and that face then meet where the last two part by less than the blend's
    /// net is off over microns of width, the three edges there are not told apart, and the check finds
    /// two of them crossed at some places of the seam. A chamfer meets that face at an angle. This
    /// reads the part's faces, not the widths: a wall that ends on a face the blend does not reach by
    /// smooth edges near its pick is not looked at.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn holds(
        &self,
        body: &Brep,
        after: &After<'_>,
        smooth: &BTreeSet<FaceId>,
        left: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<bool, InsertError> {
        let tool = Operand::from_raw(1);
        let cuts: BTreeSet<FaceId> = self.cuts.iter().copied().collect();
        let cut = |o: &Origin| matches!(o, Origin::Operand(k, Entity::Face(f)) if *k == tool && cuts.contains(f));
        let made: BTreeSet<FaceId> = after.made.iter().map(|m| m.face).collect();
        let stood: BTreeSet<FaceId> = self.walls.iter().map(|(w, _)| *w).collect();
        let mut walls: BTreeSet<FaceId> = after.of(&stood).collect();
        for (f, from) in &after.changes.faces.created {
            pay(1 + from.as_slice().len(), left, cx)?;
            if from.iter().any(cut) {
                walls.insert(*f);
            }
            let ours = from.iter().any(|o| matches!(o, Origin::Face(_)));
            if !ours && !made.contains(f) && !walls.contains(f) {
                return Ok(false);
            }
        }
        for (e, from) in &after.changes.edges.created {
            pay(1 + from.as_slice().len(), left, cx)?;
            let known = |f: &FaceId| made.contains(f) || walls.contains(f);
            if !from.iter().any(|o| matches!(o, Origin::Edge(_)))
                && !faces_of(after.body, *e).iter().any(known)
            {
                return Ok(false);
            }
        }
        // where a wall met the floor, or a face the blend runs out on, in the part itself
        let other: BTreeSet<FaceId> = self.floor.iter().chain(smooth).copied().collect();
        let now: BTreeSet<FaceId> = after.of(&other).collect();
        let mut met: BTreeSet<EdgeId> = BTreeSet::new();
        for e in edges_of(body, stood.iter().copied(), left, cx)? {
            if parts(&faces_of(body, e), &stood, &other) {
                for now in after.edges.of(e) {
                    pay(1, left, cx)?;
                    met.insert(now);
                }
            }
        }
        let ends = edges_of(after.body, walls.iter().copied(), left, cx)?;
        let anew = |e: &EdgeId| !met.contains(e) && parts(&faces_of(after.body, *e), &walls, &now);
        Ok(!ends.iter().any(anew))
    }
}

/// The side of `f`'s surface the material is on, where it is on one side alone.
fn material(body: &Brep, f: FaceId) -> Option<FaceSide> {
    let face = body.face(f)?;
    let solid = |s: FaceSide| face.shell(s).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (true, false) => Some(FaceSide::Front),
        (false, true) => Some(FaceSide::Back),
        _ => None,
    }
}

/// The box of `e`. It is read off its curve the first time, all the control points of a net's: they are
/// paid for at once before that, also where the box is kept already.
///
/// # Errors
///
/// A spent budget or a stop.
fn edge_box(
    body: &Brep,
    e: EdgeId,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Extent3d>, InsertError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let points = match edge.shape() {
        EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } => n.points().len(),
        _ => 0,
    };
    pay(1 + points, left, cx)?;
    Ok(edge.bounding_box())
}

/// The net of `face` carried on at least `reach` past its own ends in each direction that does not
/// close, as the same surface to within `tol`: each direction by as many times its own size as
/// its shortest line of control points spans, end to end, of `reach`. `None` for another surface,
/// a net closed both ways, or one whose rounding past its ends is not proved within `tol`.
pub(crate) fn carried_on(body: &Brep, face: FaceId, reach: f64, tol: f64) -> Option<Surface> {
    let Surface::Nurbs(n) = body.face(face)?.surface() else {
        return None;
    };
    let to = grown_domain(n, reach, tol)?;
    // (no joint where its own net ended: a rail would meet a knot there)
    let grown = n.lengthened(to).ok()?;
    let within = grown.apart_repeating(n, n.domain())?;
    (within <= tol).then(|| Surface::Nurbs(Arc::new(grown)))
}

/// The faces of `body`, their material on the side `under`, that the net `on` runs through at their
/// own parameters, to within `tol`: a face on it needs no new pcurves.
fn on_one_net(body: &Brep, on: &Surface, under: FaceSide, tol: f64) -> Vec<FaceId> {
    let Surface::Nurbs(grown) = on else {
        return Vec::new();
    };
    let holds = |f: &scx_brep::Face<'_>| {
        let Surface::Nurbs(n) = f.surface() else {
            return false;
        };
        // perf: one point first, the bound over the whole net only where that is on it
        let (d, at) = (n.domain(), n.domain().min());
        d.is_contained_by(&grown.domain(), 0.0)
            && (f.surface().point(at) - on.point(at)).length() <= tol
            && grown.apart_repeating(n, d).is_some_and(|by| by <= tol)
            && material(body, f.id()) == Some(under)
    };
    body.faces().filter(holds).map(scx_brep::Face::id).collect()
}

/// The domain of [`carried_on`].
fn grown_domain(n: &NurbsSurface<3>, reach: f64, tol: f64) -> Option<Extent2d> {
    let net = n.points();
    let at = |i: usize, j: usize| net.get(i, j).map(|p| Point3::new(p[0], p[1], p[2]));
    let (rows, cols) = (net.nrows(), net.ncols());
    let (i1, j1) = (rows.checked_sub(1)?, cols.checked_sub(1)?);
    let shortest = |least: f64, line: Vec3| least.min(line.length());
    let along_u = (0..cols)
        .map(|j| Some(at(i1, j)? - at(0, j)?))
        .try_fold(f64::INFINITY, |least, line| Some(shortest(least, line?)))?;
    let along_v = (0..rows)
        .map(|i| Some(at(i, j1)? - at(i, 0)?))
        .try_fold(f64::INFINITY, |least, line| Some(shortest(least, line?)))?;
    let d = n.domain();
    let by = |size: f64, along: f64| {
        if along > tol {
            size * reach / along
        } else {
            0.0
        }
    };
    let grow = Vec2::new(
        by(d.x_interval().length(), along_u),
        by(d.y_interval().length(), along_v),
    );
    if grow.x == 0.0 && grow.y == 0.0 {
        return None;
    }
    d.expanded_vec(grow)
}

/// `body` with each face of `with` on its surface, the face's own net carried on: every point
/// keeps its parameters, so nothing but the surface's record changes. `None` where the body does
/// not finish.
fn on_surfaces(body: &Brep, with: &[(FaceId, Surface)], cx: &Cx<'_>) -> Option<Brep> {
    let mut d = body.edit();
    for (face, s) in with {
        d.face_mut(*face)?.surface = s.clone();
    }
    d.finish(cx.doc).ok().map(|(b, _)| b)
}

/// Whether the blend's own numbers keep it within [`REACH_KNOWN`] sizes of its picks.
///
/// *The feet.* Between flat faces at a wedge `w` everywhere from `lo` to `hi`, with `q` the cotangent
/// of half the smaller of `lo` and `pi - hi`: a ball of radius `s` stands `s cot(w/2) <= q s` back from
/// the edge, and so do offsets of at most `s`. A chord `s` wide is less than that or `s` back. A
/// chamfer's setbacks of at most `s` become offsets of at most `s q` at the wedge they are read at, which
/// are at most `s q^2` back at any other. So `q^2` sizes hold every one, and 3 every wedge from 60 to 120
/// degrees. A distance and an angle say nothing of the second setback without the wedge, and a smooth
/// section may start farther back than its ball: neither is asked for here.
///
/// *Along the edges.* A blend that ends at an open end of a pick runs on over the face there, as far
/// as that leans. So each vertex of a pick has two picks of one ask there, and none has a setback; two
/// that turn by an angle from straight on meet at the feet's distance over the sine of half the angle
/// between them. That takes equal setbacks: lines set back unequally from two nearly straight picks can
/// meet much farther along.
///
/// So it allows a try and proves nothing, least of all for faces that bend: what the blend did is read
/// afterwards ([`blended_under`]).
///
/// # Errors
///
/// A spent budget or a stop.
// perf: the wedge's bounds along each pick, a few dozen enclosures each
fn reach_is_known(
    body: &Brep,
    (asks, opts, each): (&[BlendAsk], &BlendOptions, &[Pick]),
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    pay(asks.len(), left, cx)?;
    let known = |a: &BlendAsk| {
        let size = &a.size;
        !matches!(a.section, Section::Smooth { .. })
            && !matches!(
                size,
                Size::Touches(_) | Size::Chamfer(Chamfer::DistanceAngle { .. })
            )
    };
    if !opts.setbacks.is_empty() || !asks.iter().all(known) {
        return Ok(false);
    }
    let mut ends: BTreeMap<VertexId, Vec<(usize, Vec3, f64)>> = BTreeMap::new();
    for p in each {
        pay(1, left, cx)?;
        let (Some(e), Some([from, to])) = (body.edge(p.edge), edge_ends_along(body, p.edge)) else {
            return Ok(false);
        };
        let lo = noted(left, cx, |b, _| {
            narrowest_wedge(body, p.edge, WEDGE_GAP, &|_| false, b)
        });
        pay(0, left, cx)?;
        let hi = noted(left, cx, |b, _| {
            widest_wedge(body, p.edge, WEDGE_GAP, &|_| false, b)
        });
        pay(0, left, cx)?;
        let (Ok(lo), Ok(hi)) = (lo, hi) else {
            return Ok(false);
        };
        let q = 1.0 / fmath::tan(0.5 * lo.bound.min(PI - hi));
        let feet = q * q;
        if feet.is_nan() || feet > REACH_KNOWN {
            return Ok(false);
        }
        let [start, end] = e.ends();
        ends.entry(start).or_default().push((p.ask, from, feet));
        ends.entry(end).or_default().push((p.ask, -to, feet));
    }
    let meet = |at: &Vec<(usize, Vec3, f64)>| {
        let [(ask, a, near), (other, b, far)] = at.as_slice() else {
            return false;
        };
        let half = (0.5 * (1.0 - a.dot(*b))).max(0.0).sqrt();
        ask == other && near.max(*far) <= REACH_KNOWN * half
    };
    Ok(ends.values().all(meet))
}

/// The piece of `part`, which is `body` with some faces on longer nets, in the box round the picks
/// ([`ROUND_PICKS`]), what changed, and the smaller box a blend on it has to stay in ([`OFF_ENDS`]). The
/// split by the floor's net and what the blend took are both read off faces that lie on each other, at a
/// cost that grows with the square of what is on them. `None`, the part worked on whole, where at most
/// [`FAR_FACES`] faces are past the box, where how far the blend reaches is not known
/// ([`reach_is_known`]), or where the box does not cut.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: the boxes of the faces are read already; one Boolean with a block of six faces, only in a part of
// many
fn near_picks(
    body: &Brep,
    part: &Brep,
    asked: (&[BlendAsk], &BlendOptions, &[Pick]),
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Changes, Extent3d)>, InsertError> {
    let mut boxes: Option<[Extent3d; 2]> = None;
    for p in asked.2 {
        let Some(held) = edge_box(body, p.edge, left, cx)? else {
            return Ok(None);
        };
        let past = |sizes: f64| held.expanded(sizes * p.reach);
        let (Some(round), Some(within)) = (past(ROUND_PICKS), past(ROUND_PICKS - OFF_ENDS)) else {
            return Ok(None);
        };
        boxes = Some(boxes.map_or([round, within], |[r, w]| [r.union(round), w.union(within)]));
    }
    let Some([round, within]) = boxes else {
        return Ok(None);
    };
    pay(body.faces().len(), left, cx)?;
    let past = |f: &scx_brep::Face<'_>| {
        (f.bounding_box()).is_some_and(|held| held.min_distance_squared(&round) > 0.0)
    };
    if body.faces().filter(past).count() <= FAR_FACES || !reach_is_known(body, asked, left, cx)? {
        return Ok(None);
    }
    let Some(at) = Frame::new(round.min(), Vec3::Z, Vec3::X) else {
        return Ok(None);
    };
    let size = [round.x_length(), round.y_length(), round.z_length()].map(Length::from_mm);
    let block = on_balance(left, cx, |cx| scx_make::block(&at, size, cx), |_| 0)?;
    let Ok(block) = block else {
        return Ok(None);
    };
    let work = |r: &Result<Done<NoItems>, _>| r.as_ref().map_or(0, |d| d.report.work);
    let cut = |cx: &mut Cx<'_>| boolean(part, &block.body, BooleanOp::Intersect, cx);
    match on_balance(left, cx, cut, work)? {
        Ok(cut) => Ok(Some((cut.body, cut.changes, within))),
        Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
        Err(_) => Ok(None),
    }
}

/// The part of a body on one side of a surface ([`side_of`]).
struct Part {
    body: Brep,
    changes: Changes,
    /// Its faces on the surface, cut by it.
    by: Vec<FaceId>,
}

impl Part {
    /// This with each face the cut made one with those beside it on the same record: the floor and
    /// what the walls stood on, which the blend runs over. Two that are not made one stay two, and
    /// a vertex of `kept` stays: where a rim touches a wall's foot the wall touches what the blend
    /// takes, and is found there at the vertex the part has.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn one_face_across(
        self,
        kept: &BTreeSet<VertexId>,
        left: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Self, InsertError> {
        let none = BTreeSet::new();
        pay(self.body.edges().len(), left, cx)?;
        let mut d = self.body.edit();
        let mut at = BTreeSet::new();
        let cut = self.by.iter().filter_map(|f| self.body.face(*f));
        for e in cut.flat_map(|f| f.uses().map(|u| u.edge().id())) {
            // (a merge reads the rims of both)
            edges_of(&self.body, faces_of(&self.body, e), left, cx)?;
            if d.merge_faces_across(e, &none, cx.doc).is_ok() {
                at.extend(self.body.edge(e).into_iter().flat_map(scx_brep::Edge::ends));
            }
        }
        if at.is_empty() {
            return Ok(self);
        }
        at.retain(|v| !kept.contains(v));
        pay(self.body.edges().len() + self.body.faces().len(), left, cx)?;
        d.join_edges_among(&at, cx.doc);
        let Ok((body, changes)) = d.finish(cx.doc) else {
            return Ok(self);
        };
        let faces = changes.faces.kept_index(|n| pay(n, left, cx))?;
        let by = self.by.iter().flat_map(|f| faces.of(*f)).collect();
        let paid = |n| pay(n, left, cx);
        Ok(Self {
            by,
            changes: (self.changes).then_by(changes, &body, |o| o, paid)?,
            body,
        })
    }
}

/// What of `body` is on the `side` of `by`. `None` where `by` does not divide it or does not reach
/// a part of it, or the split or the part is refused.
///
/// # Errors
///
/// As a [`step`] at the pick `at`.
fn side_of(
    body: &Brep,
    (by, side): (&Surface, FaceSide),
    at: EdgeId,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Part>, InsertError> {
    let work = |r: &Result<Sides, _>| r.as_ref().map_or(0, |s| s.done.report.work);
    let sides = on_balance(left, cx, |cx| split(body, &Tool::Surface(by), cx), work)?;
    #[cfg(test)]
    let sides = tests::injected(sides, tests::At::Split, cx.stop);
    let Some(sides) = step(sides, at, cx)? else {
        return Ok(None);
    };
    // a part `by` does not reach is on neither side: it would be lost
    if sides.all_on_a_side().is_err() {
        return Ok(None);
    }
    let keep = match side {
        FaceSide::Front => &sides.front,
        FaceSide::Back => &sides.back,
    };
    if keep.is_empty() {
        return Ok(None);
    }
    let whole = &sides.done.body;
    pay(whole.faces().len() + whole.edges().len(), left, cx)?;
    let Ok((part, parted)) = sides.done.body.part(keep, cx.doc) else {
        return Ok(None);
    };
    let tool = |o: &Origin| matches!(o, Origin::Operand(k, Entity::Face(_)) if k.raw() == 1);
    let faces = &sides.done.changes.faces;
    let by = faces
        .created
        .iter()
        .filter(|(f, from)| from.iter().any(tool) && part.face(*f).is_some())
        .map(|(f, _)| *f)
        .collect();
    let changes = (sides.done.changes).then_by(parted, &part, |o| o, |n| pay(n, left, cx))?;
    Ok(Some(Part {
        body: part,
        changes,
        by,
    }))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use scx_boolean::{BooleanDefect, BooleanError, BooleanRefusal};
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings, WarningKind};
    use scx_brep::{Document, Origins};
    use scx_num::budget::Stop;
    use scx_num::vector2d::Point2;

    use super::*;

    /// A step of the route, for a failure put in its place.
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub(super) enum At {
        Split,
        Blend,
        Subtract,
        Cut,
    }

    /// A step's failure of either kind.
    pub(super) trait Broken {
        fn broken(defect: bool) -> Self;
    }

    impl Broken for BooleanError {
        fn broken(defect: bool) -> Self {
            let operand = Operand::from_raw(0);
            if defect {
                let (b, _) = plate(0);
                let face = b.faces().next().unwrap().id();
                Self::Defect(BooleanDefect::NoFaceBox { operand, face })
            } else {
                Self::Refused(BooleanRefusal::OtherDocument { operand })
            }
        }
    }

    impl Broken for InsertError {
        fn broken(defect: bool) -> Self {
            if defect {
                Self::Full
            } else {
                Self::OtherDocument
            }
        }
    }

    /// How a step fails: its defect, a refusal, or a refusal with the call's stop set in it.
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub(super) enum How {
        Defect,
        Refusal,
        Stop,
    }

    /// The failures asked for: the call's stop (by address, so the tests beside it run as they are),
    /// the step and how it fails.
    static INJECT: std::sync::Mutex<Vec<(usize, At, How)>> = std::sync::Mutex::new(Vec::new());

    /// `made`, or the failure asked for this step of the call `stop` is of ([`INJECT`]).
    pub(super) fn injected<T, E: Broken>(made: Result<T, E>, at: At, stop: &Stop) -> Result<T, E> {
        let mut asked = INJECT.lock().unwrap();
        let key = std::ptr::from_ref(stop) as usize;
        let Some(i) = (asked.iter()).position(|(k, a, _)| *k == key && *a == at) else {
            return made;
        };
        let (_, _, how) = asked.remove(i);
        drop(asked);
        if how == How::Stop {
            stop.set();
        }
        Err(E::broken(how == How::Defect))
    }

    /// A plate 40 x 30 x 10 with `posts` posts far from a hole of radius 5 that touches the wall on
    /// it (its foot in two edges, parted at the touch), every face a net, and the hole's rim.
    fn plate(posts: u32) -> (Brep, Vec<EdgeId>) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let at = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let block = |x: f64, y: f64, z: f64, size: [f64; 3], cx: &mut Cx<'_>| {
            scx_make::block(&at(x, y, z), size.map(mm), cx)
                .unwrap()
                .body
        };
        let mut b = block(0.0, 0.0, -10.0, [40.0, 30.0, 10.0], cx);
        let wall = block(0.0, 20.0, 0.0, [40.0, 10.0, 10.0], cx);
        b = boolean(&b, &wall, BooleanOp::Union, cx).unwrap().body;
        for i in 0..posts {
            let post = block(1.0 + 2.0 * f64::from(i), 1.0, 0.0, [1.0, 1.0, 1.0], cx);
            b = boolean(&b, &post, BooleanOp::Union, cx).unwrap().body;
        }
        let hole = scx_make::cylinder(&at(20.0, 15.0, -5.0), mm(5.0), mm(5.0), cx).unwrap();
        b = boolean(&b, &hole.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let on_rim = |p: Point3| {
            p.z.abs() < 1e-7 && (Vec2::new(p.x - 20.0, p.y - 15.0).length() - 5.0).abs() < 1e-7
        };
        let rim = (b.edges())
            .filter(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    ([0.0, 0.3, 1.0].into_iter()).all(|t| on_rim(curve.point(interval.evaluate(t))))
                }
                EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect();
        (b, rim)
    }

    /// A chamfer of 2 on `edges`.
    fn chamfer(edges: Vec<EdgeId>) -> BlendAsk {
        BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(2.0))),
            section: Section::Chord,
        }
    }

    /// `f` on a context of `budget` units and `stop`, geometry promotion disabled, with what was charged.
    fn with<T>(budget: u64, stop: &Stop, f: impl FnOnce(&mut Cx<'_>) -> T) -> (T, u64) {
        let doc = Document::default();
        let settings = Settings::new()
            .with_budget(budget)
            .with_geometry_promotion_disabled(true);
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let made = f(cx);
        (made, cx.scratch.charged())
    }

    /// The feet beside a rim's blend, found with `budget` units, and what that charged.
    fn feet(
        body: &Brep,
        rim: &[EdgeId],
        budget: u64,
        stop: &Stop,
    ) -> (Result<Vec<usize>, InsertError>, u64) {
        with(budget, stop, |cx| {
            let left = &mut Budget::new(cx.settings.budget);
            let each = picks_by(&[chamfer(rim.to_vec())], |n| pay(n, left, cx))?.unwrap();
            let found = floors(body, &each, left, cx)?;
            Ok(found.iter().map(|f| f.walls.len()).collect())
        })
    }

    /// The route on the plate's rim, entered with `before` units charged already.
    fn route(
        asks: &[BlendAsk],
        (budget, before): (u64, u64),
        route: Route,
        stop: &Stop,
    ) -> (Result<Option<Blended>, InsertError>, u64) {
        let (b, _) = plate(1);
        with(budget, stop, |cx| {
            cx.scratch.note_charged(before);
            blend_beside_net_walls(&b, asks, &BlendOptions::default(), route, 0, cx)
        })
    }

    /// A flat net at x = 4 cuts a block 10 x 10 x 10, and the side asked for is 400 or 600. With a
    /// second block clear of the net there is no such side: that block is on neither, and is not dropped.
    #[test]
    fn a_part_the_net_does_not_reach_gives_the_route_up() {
        let mm = Length::from_mm;
        let frame = |x: f64, z| Frame::new(Point3::new(x, -1.0, -1.0), z, Vec3::Y).unwrap();
        let over = Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(12.0, 12.0)).unwrap();
        let flat = scx_surface::Plane::new(frame(4.0, Vec3::X));
        let net = Surface::Nurbs(Arc::new(flat.to_nurbs(&over).unwrap()));
        let stop = Stop::new();
        for (far, side, volume) in [
            (false, FaceSide::Front, Some(600.0)),
            (false, FaceSide::Back, Some(400.0)),
            (true, FaceSide::Front, None),
            (true, FaceSide::Back, None),
        ] {
            let (kept, _) = with(u64::MAX, &stop, |cx| {
                let block = |x: f64, cx: &mut Cx<'_>| {
                    let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
                    scx_make::block(&at, [mm(10.0); 3], cx).unwrap().body
                };
                let mut body = block(0.0, cx);
                if far {
                    let clear = block(30.0, cx);
                    body = boolean(&body, &clear, BooleanOp::Union, cx).unwrap().body;
                }
                let at = body.edges().next().unwrap().id();
                let left = &mut Budget::unlimited();
                side_of(&body, (&net, side), at, left, cx)
            });
            let size = kept.unwrap().map(|part| {
                let accuracy = scx_mass::RelAccuracy::new(1e-9).unwrap();
                let (mut scratch, left) = (Scratch::new(), &mut Budget::unlimited());
                scx_mass::volume(&part.body, accuracy, &mut scratch, left, &stop)
                    .unwrap()
                    .value
            });
            match (size, volume) {
                (None, None) => {}
                (Some(got), Some(want)) => assert!((got - want).abs() < 1e-6, "{side:?}: {got}"),
                other => panic!("{far} {side:?}: {other:?}"),
            }
        }
    }

    /// Each edge of the floor is paid for before its box is read against the rim's: four edges a post
    /// more, a budget one short of the edges is spent there, and a stop is seen.
    #[test]
    fn the_feet_beside_a_rim_are_paid_for_before_they_are_read() {
        let stop = Stop::new();
        let [few, many] = [2, 10].map(|posts| {
            let (b, rim) = plate(posts);
            let (found, charged) = feet(&b, &rim, u64::MAX, &stop);
            assert_eq!(found.unwrap(), [2]);
            let edges = u64::from(4 * posts);
            let short = feet(&b, &rim, edges, &stop).0;
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            charged
        });
        assert!(many >= few + 32, "{few} units, then {many}");
        let (b, rim) = plate(1);
        let set = Stop::new();
        set.set();
        let stopped = feet(&b, &rim, u64::MAX, &set).0;
        assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
    }

    /// The route is on one balance, from what was spent before it: the report holds all of it, a
    /// budget short of it is spent, by one step's last piece of work at the most over, and a set stop
    /// or a budget spent before is seen before anything is read.
    #[test]
    fn the_blend_beside_a_net_wall_is_on_what_the_call_has_left() {
        let stop = Stop::new();
        let (_, rim) = plate(1);
        let asks = [chamfer(rim.clone())];
        let run = |grant, before| route(&asks, (grant, before), Route::Chosen, &stop);
        let (made, whole) = run(u64::MAX, 0);
        assert_eq!(made.unwrap().unwrap().done.report.work, whole);
        let (made, more) = run(whole + 1_000, 1_000);
        assert_eq!(
            made.unwrap().unwrap().done.report.work,
            more,
            "with 1,000 spent before"
        );
        for grant in [
            whole / 8,
            whole / 4,
            whole / 2,
            whole - whole / 8,
            whole - 1,
        ] {
            let (made, charged) = run(grant, 0);
            let spent = matches!(made, Err(InsertError::Exhausted(e)) if e.limit == grant);
            assert!(spent, "{grant} of {whole}");
            assert!(
                charged <= grant + whole / 20,
                "{charged} noted on {grant} of {whole}"
            );
        }
        // the picks are read on it too: one named twice at the end is found after all are paid for
        let twice: Vec<EdgeId> = (0..500)
            .map(EdgeId::from_raw)
            .chain([EdgeId::from_raw(0)])
            .collect();
        let (made, charged) = route(
            &[chamfer(twice.clone())],
            (u64::MAX, 0),
            Route::Chosen,
            &stop,
        );
        assert!(made.unwrap().is_none() && charged == 502, "{charged}");
        let (made, charged) = route(&[chamfer(twice)], (100, 0), Route::Chosen, &stop);
        assert!(
            matches!(made, Err(InsertError::Exhausted(_))) && charged == 101,
            "{charged}"
        );
        assert!(matches!(
            run(1_000, 1_000).0,
            Err(InsertError::Exhausted(_))
        ));
        let set = Stop::new();
        set.set();
        let (made, charged) = route(&asks, (u64::MAX, 0), Route::Chosen, &set);
        assert!(matches!(made, Err(InsertError::Stopped)) && charged <= 1);
    }

    /// The route's balance is the operation's own: where it runs out, the scratch counts that
    /// ([`scx_brep::op::Scratch::overruns`], row `PF4948`), and where it has enough not.
    #[test]
    fn a_route_beside_a_net_wall_out_of_budget_is_counted() {
        let (b, _) = plate(1);
        // one edge named twice: found after all are paid for, and nothing is blended
        let twice: Vec<EdgeId> = [0, 1, 2, 0].map(EdgeId::from_raw).to_vec();
        let asks = [chamfer(twice)];
        let run = |grant| {
            let (opts, how) = (BlendOptions::default(), Route::Chosen);
            with(grant, &Stop::new(), |cx| {
                let made = blend_beside_net_walls(&b, &asks, &opts, how, 0, cx);
                (made.map(|made| made.is_some()), cx.scratch.overruns())
            })
        };
        let ((made, none), work) = run(u64::MAX);
        assert!(matches!(made, Ok(false)) && none == 0, "{made:?} {none}");
        let ((made, none), _) = run(work);
        assert!(matches!(made, Ok(false)) && none == 0, "{made:?} {none}");
        for grant in 0..work {
            let ((made, some), _) = run(grant);
            let spent = matches!(made, Err(InsertError::Exhausted(e)) if e.limit == grant);
            assert!(spent && some == 1, "{grant}: {made:?} {some}");
        }
    }

    /// Built after the blend's refusal it owes a retry of scx's own on each face it makes; judged into
    /// the wall it owes none.
    #[test]
    fn the_blend_beside_a_net_wall_owes_its_retry() {
        let stop = Stop::new();
        let (_, rim) = plate(1);
        let owed = |how| {
            let (made, _) = route(&[chamfer(rim.clone())], (u64::MAX, 0), how, &stop);
            let made = made.unwrap().unwrap();
            // (a face's debt is told on its edges)
            let retry = |f: FaceId| {
                let owed = Owed::ScxRetry;
                let edges = made
                    .done
                    .body
                    .face(f)
                    .unwrap()
                    .uses()
                    .map(|u| u.edge().id());
                let edges: BTreeSet<Entity> = edges.map(Entity::Edge).collect();
                (made.done.report.warnings.iter())
                    .any(|w| w.kind == WarningKind::Sampled { owed } && edges.contains(&w.entity))
            };
            assert!(!made.made.is_empty());
            made.made.iter().map(|m| retry(m.face)).collect::<Vec<_>>()
        };
        assert!(owed(Route::ScxRetry).iter().all(|o| *o));
        assert!(!owed(Route::Chosen).iter().any(|o| *o));
    }

    /// A step's defect is the route's answer, named by the pick; a step that does not take the
    /// geometry leaves the blend's refusal standing.
    #[test]
    fn a_defect_of_a_step_beside_a_net_wall_is_not_hidden() {
        let (_, rim) = plate(1);
        for at in [At::Split, At::Blend, At::Subtract, At::Cut] {
            for how in [How::Defect, How::Refusal] {
                let stop = Stop::new();
                let key = std::ptr::from_ref(&stop) as usize;
                INJECT.lock().unwrap().push((key, at, how));
                let asks = [chamfer(rim.clone())];
                let (made, _) = route(&asks, (u64::MAX, 0), Route::Chosen, &stop);
                let asked = INJECT.lock().unwrap().iter().any(|(k, ..)| *k == key);
                assert!(!asked, "{at:?}: not reached");
                if how == How::Defect {
                    let e = made.map(|_| ()).unwrap_err();
                    assert_eq!(e.kind(), ErrorKind::Defect, "{at:?}: {e:?}");
                    let named =
                        matches!(&e, InsertError::RunOutDefect { edge, .. } if *edge == rim[0]);
                    assert!(named, "{at:?}: {e:?}");
                } else {
                    assert!(made.unwrap().is_none(), "{at:?}");
                }
            }
        }
    }

    /// On a part with many faces far off, a step that fails on the piece round the picks, by a refusal or
    /// a defect, leaves the blend to the whole part: the same faces, for more work. All of it is on the
    /// one balance: a short grant is spent as itself wherever it ends, and a stop set in the piece's
    /// step is seen.
    #[test]
    fn what_fails_on_the_piece_round_the_picks_is_made_on_the_whole_part() {
        let (b, rim) = plate(10);
        let ask = |size: f64| BlendAsk {
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(size))),
            ..chamfer(rim.clone())
        };
        let run = |fails: Option<(At, How)>, grant| {
            let stop = Stop::new();
            let key = std::ptr::from_ref(&stop) as usize;
            if let Some((at, how)) = fails {
                INJECT.lock().unwrap().push((key, at, how));
            }
            let made = with(grant, &stop, |cx| {
                let opts = BlendOptions::default();
                blend_beside_net_walls(&b, &[ask(1.0)], &opts, Route::Chosen, 0, cx)
            });
            let mut asked = INJECT.lock().unwrap();
            let reached = !asked.iter().any(|(k, ..)| *k == key);
            asked.retain(|(k, ..)| *k != key);
            (made.0, made.1, reached)
        };
        let shape = |made: Result<Option<Blended>, InsertError>| {
            let made = made.unwrap().unwrap();
            let body = &made.done.body;
            (body.faces().len(), body.edges().len(), made.made.len())
        };
        let (made, on_piece, _) = run(None, u64::MAX);
        let want = shape(made);
        for at in [At::Split, At::Blend, At::Subtract] {
            for how in [How::Defect, How::Refusal] {
                let (made, work, reached) = run(Some((at, how)), u64::MAX);
                assert!(reached && work > on_piece, "{at:?}, {how:?}: {work}");
                assert_eq!(shape(made), want, "{at:?}, {how:?}");
            }
            let (made, _, reached) = run(Some((at, How::Stop)), u64::MAX);
            assert!(
                reached && matches!(made, Err(InsertError::Stopped)),
                "{at:?}"
            );
        }
        let fails = Some((At::Subtract, How::Refusal));
        let whole = run(fails, u64::MAX).1;
        for grant in (1..8).map(|k| whole * k / 8).chain([whole - 1]) {
            let made = run(fails, grant).0;
            let spent = matches!(made, Err(InsertError::Exhausted(e)) if e.limit == grant);
            assert!(spent, "{grant} of {whole}");
        }
        assert_eq!(shape(run(fails, whole).0), want);
    }

    /// How far a blend reaches is known by its numbers on a square rim, whatever the size, and not for a
    /// distance and an angle, a smooth section, or picks that end where no other goes on.
    #[test]
    fn a_blends_reach_is_known_by_its_own_numbers() {
        let (b, rim) = plate(0);
        let along = faces_of(&b, rim[0])[0];
        let known = |edges: &[EdgeId], size: Size, section: Section| {
            let asks = [BlendAsk {
                edges: edges.to_vec(),
                size,
                section,
            }];
            let opts = BlendOptions::default();
            let stop = Stop::new();
            let (known, _) = with(u64::MAX, &stop, |cx| {
                let left = &mut Budget::new(u64::MAX);
                let each = picks_by(&asks, |n| pay(n, left, cx))?.unwrap();
                reach_is_known(&b, (&asks, &opts, &each), left, cx)
            });
            known.unwrap()
        };
        let mm = Length::from_mm;
        let equal = Size::Chamfer(Chamfer::Equal(mm(2.0)));
        assert!(known(&rim, equal.clone(), Section::Chord));
        assert!(known(&rim, Size::Radius(mm(4.0)), Section::Circle));
        assert!(known(&rim, Size::ChordWidth(mm(1.0)), Section::Circle));
        let angled = Chamfer::DistanceAngle {
            distance: mm(2.0),
            angle: 0.7,
            along,
        };
        assert!(!known(&rim, Size::Chamfer(angled), Section::Chord));
        assert!(rim.len() > 1);
        assert!(!known(&rim[..1], equal, Section::Chord));
    }

    /// `f` paid for as the route pays, `grant` units in all, the stop set once `stop_at` are spent.
    /// What it gave, and the units noted.
    fn paying<T>(
        (grant, stop_at): (u64, u64),
        f: impl FnOnce(&mut dyn FnMut(usize) -> Result<(), InsertError>) -> Result<T, InsertError>,
    ) -> (Result<T, InsertError>, u64) {
        let stop = Stop::new();
        with(grant, &stop, |cx| {
            let left = &mut Budget::new(grant);
            f(&mut |n| {
                if left.used() >= stop_at {
                    stop.set();
                }
                pay(n, left, cx)
            })
        })
    }

    /// A list of chamfers of two distances, each along a face whose piece beside its edge the history
    /// names last of 1,000: found, every piece read paid for, and ended inside that walk by a short grant
    /// and by a stop.
    #[test]
    fn a_chamfers_first_face_is_paid_for_as_it_is_looked_for() {
        const PIECES: u32 = 1_000;
        let (b, rim) = plate(1);
        let old = FaceId::from_raw(5_000);
        let floor = |e: EdgeId| {
            let level = |f: &FaceId| {
                let ends = b.face(*f).unwrap().uses().map(|u| u.edge().id());
                ends.filter(|x| rim.contains(x)).count() == rim.len()
            };
            faces_of(&b, e).into_iter().find(level).unwrap()
        };
        let floor = floor(rim[0]);
        let mut before = Changes::default();
        let from = || Origins::new(vec![Origin::Face(old)]);
        before.faces.created = (6_000..6_000 + PIECES)
            .map(|k| (FaceId::from_raw(k), from()))
            .chain([(floor, from())])
            .collect();
        let asks: Vec<BlendAsk> = (rim.iter())
            .map(|e| BlendAsk {
                edges: vec![*e],
                size: Size::Chamfer(Chamfer::Distances {
                    first: Length::from_mm(1.0),
                    second: Length::from_mm(2.0),
                    along: old,
                }),
                section: Section::Chord,
            })
            .collect();
        let Ok(each) = picks_by(&asks, |_| Ok::<(), std::convert::Infallible>(()));
        let each = each.unwrap();
        let found: Vec<Vec<EdgeId>> = rim.iter().map(|e| vec![*e]).collect();
        let opts = BlendOptions::default();
        let run = |limits| {
            paying(limits, |pay| {
                carried_by(
                    (&b, &b, &before),
                    (&asks, &opts),
                    (&each, &found),
                    1e-5,
                    pay,
                )
            })
        };
        let (on, whole) = run((u64::MAX, u64::MAX));
        for a in on.unwrap().unwrap().0 {
            let Size::Chamfer(c) = a.size else { panic!() };
            assert_eq!(c.along(), Some(floor));
        }
        let walks = u64::from(PIECES) * asks.len() as u64;
        assert!(whole > walks, "{whole} for {walks} pieces read");
        // the last walk is the end of the work
        let inside = whole - u64::from(PIECES) / 2;
        let (on, noted) = run((inside, u64::MAX));
        assert!(
            matches!(on, Err(InsertError::Exhausted(_))) && noted == inside + 1,
            "{noted}"
        );
        let (on, noted) = run((u64::MAX, inside));
        assert!(
            matches!(on, Err(InsertError::Stopped)) && noted == inside + 1,
            "{noted}"
        );
    }

    /// The changes made the blend's own are paid for through every kind's records, not by the faces
    /// alone.
    #[test]
    fn the_changes_of_every_kind_are_paid_for_as_they_are_made_the_blends() {
        let tool = |n: u32| {
            let from = Origin::Operand(Operand::from_raw(1), Entity::Vertex(VertexId::from_raw(n)));
            Origins::new(vec![from])
        };
        let mut changes = Changes::default();
        changes.vertices.created = (0..500).map(|k| (VertexId::from_raw(k), tool(k))).collect();
        let run = |limits| paying(limits, |pay| own_by(changes.clone(), &[], pay));
        let (own, whole) = run((u64::MAX, u64::MAX));
        assert!(whole >= 1_000, "{whole}");
        let own = own.unwrap();
        assert!(
            own.vertices
                .created
                .iter()
                .all(|(_, from)| from.as_slice() == [Origin::Free])
        );
        let (own, noted) = run((300, u64::MAX));
        assert!(
            matches!(own, Err(InsertError::Exhausted(_))) && noted == 301,
            "{noted}"
        );
        let (own, noted) = run((u64::MAX, 300));
        assert!(
            matches!(own, Err(InsertError::Stopped)) && noted == 301,
            "{noted}"
        );
    }
}
