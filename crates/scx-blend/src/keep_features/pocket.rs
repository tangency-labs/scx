// Written for solidcorex. Apache-2.0.
//! A hole that ends inside a boss keeps its end (scx issue 4047).
//!
//! Under a concave blend a boss is taken off with its foot's loop and put back as its own faces closed by the
//! support ([`super::alone`]). A hole drilled from the part's other side up into the boss is bounded by no face
//! of the boss: the boss taken off left the hole's end standing out of the support, and put back it filled the
//! hole up to there, and nothing said so. Under a blend that takes material away, and beside a bore through the
//! boss, the support does not heal over such a hole and the blend was refused.
//!
//! So such a hole is taken off before the features are, and cut again after them, as if it were drilled
//! last. Which hole is asked goes by the material: one of its faces reaches into the boss's box above the
//! support. That chooses a route and proves nothing, and needs not: a hole that only passes the boss by comes back
//! as it was, whole.
//!
//! - **Lifted** ([`hole`]): a hole that is closed but for one mouth, an inner loop of one face, goes with its faces
//!   and that loop, and comes back as the same faces with the mouth for a lid. No geometry is computed for either.
//!   A stepped hole goes whole. Where that is not told but a step inside it is (most of a ball, its poles beside the
//!   hole), that step goes first and the rest in the next round.
//! - **Filled** ([`fill_air`]): a hole that is not so (one that runs into a groove, whose mouth lies on a face beside an
//!   asked edge, or that has one itself) stays on the body, and only the air
//!   inside the boss is filled: what the boss closed by its support has that the body does not. The rest of the hole
//!   is blended as it is.
//!
//! A bore open at the boss's top is bounded by faces of the boss and is none of these: it goes on up
//! through the fill (row `PF8695`). So does a hole that runs into such a bore.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Event};
use scx_brep::{Brep, Changes, EdgeId, Entity, FaceId, Origin, RegionId};
use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::vector3d::Vec3;

use super::alone::{self, Alone, Of};
use super::{
    Column, Feature, KeepError, Kept, Kit, Walk, ahead, carried_over, hole_in, kept_in_steps,
    less_solids, named_again, op, paid_box, solid_regions, solids, then_paid, tool_is_new,
};
use crate::corner::BlendOptions;
use crate::insert::reported;
use crate::straight_on::{reading, within_budget};
use crate::{BlendAsk, Blended, InsertError};

/// The body with the holes that end inside its bosses taken off or filled.
pub(super) struct Without {
    body: Brep,
    changes: Changes,
    /// What is cut again, in the order it was taken, each with the face it is refused by and with the names of the
    /// body's entities it is made of.
    cuts: Vec<(FaceId, Kit)>,
}

/// A boss of the request and what reaches into it.
struct Reached<'k> {
    boss: &'k Feature,
    /// The bores in its faces, features of their own ([`super::bores`]).
    bores: Vec<&'k Feature>,
    /// The faces of the boss and of those bores.
    own: BTreeSet<FaceId>,
    /// The others whose box meets the boss's above its support.
    by: Vec<FaceId>,
}

/// The bosses of `kept` that faces not their own may reach into (module docs).
///
/// # Errors
///
/// A spent budget and a stop.
fn reached_into<'k>(
    body: &Brep,
    kept: &'k Kept,
    walk: &mut Walk<'_>,
) -> Result<Vec<Reached<'k>>, InsertError> {
    let mut found = Vec::new();
    // each face's box, read once for all the bosses
    let mut boxes: BTreeMap<FaceId, Option<Extent3d>> = BTreeMap::new();
    // the bores by the face each opens in
    let mut bores: BTreeMap<FaceId, Vec<&Feature>> = BTreeMap::new();
    for f in &kept.features {
        walk.step()?;
        if f.through.is_some() {
            bores.entry(f.support).or_default().push(f);
        }
    }
    for boss in &kept.features {
        walk.step()?;
        let Some(Column { frame, .. }) = &boss.column else {
            continue;
        };
        if boxes.is_empty() {
            for face in body.faces_by(|n| walk.pay(n as u64))? {
                walk.step()?;
                boxes.insert(face.id(), paid_box(face, true, walk)?);
            }
        }
        walk.steps(boss.faces.len())?;
        let mut own: BTreeSet<FaceId> = boss.faces.iter().copied().collect();
        let mut of_boss = Vec::new();
        for face in &own {
            walk.step()?;
            for &bore in bores.get(face).into_iter().flatten() {
                walk.step()?;
                let on = bore.through.as_ref().map(|t| t.base);
                if bore.support != boss.support && on == Some(boss.support) {
                    of_boss.push(bore);
                }
            }
        }
        for bore in &of_boss {
            walk.steps(bore.faces.len())?;
            own.extend(bore.faces.iter().copied());
        }
        let mut hull = Hull3d::EMPTY;
        let mut whole = true;
        for x in &boss.faces {
            walk.step()?;
            match boxes.get(x) {
                Some(Some(b)) => hull.add_extent(*b),
                _ => whole = false,
            }
        }
        let held = hull.finish().filter(|_| whole);
        let (o, up) = (frame.origin(), Vec3::from(frame.z()));
        let into = |b: Option<Extent3d>| {
            let (Some(held), Some(b)) = (held, b) else {
                return true;
            };
            !b.are_disjoint(&held, 0.0) && b.corners().iter().any(|c| (*c - o).dot(up) > 0.0)
        };
        let mut by = Vec::new();
        for (&face, &b) in &boxes {
            walk.step()?;
            if face != boss.support && !own.contains(&face) && into(b) {
                by.push(face);
            }
        }
        if !by.is_empty() {
            found.push(Reached {
                boss,
                bores: of_boss,
                own,
                by,
            });
        }
    }
    Ok(found)
}

/// The edges of `asks`.
///
/// # Errors
///
/// A spent budget and a stop.
fn asked_edges(asks: &[BlendAsk], walk: &mut Walk<'_>) -> Result<BTreeSet<EdgeId>, InsertError> {
    let mut asked = BTreeSet::new();
    for a in asks {
        walk.steps(1 + a.edges.len())?;
        asked.extend(a.edges.iter().copied());
    }
    Ok(asked)
}

/// The faces of `at` at a corner of an `asked` edge: a hole's mouth there may lie in a blend's band, under a fill
/// that would close it.
///
/// # Errors
///
/// A spent budget and a stop.
fn beside_asked(
    at: &Brep,
    asked: &BTreeSet<EdgeId>,
    walk: &mut Walk<'_>,
) -> Result<BTreeSet<FaceId>, InsertError> {
    at.read_stars_by(|n| walk.steps(n))?;
    let mut blended = BTreeSet::new();
    for &e in asked {
        walk.step()?;
        for v in at.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
            for x in at.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
                walk.steps(1 + x.fins().len())?;
                blended.extend(x.fins().map(|fin| fin.face));
            }
        }
    }
    Ok(blended)
}

/// The hole that `seed` is a face of, with the face its mouth is a loop of, where it can be lifted: every edge of
/// its faces is between two of them or in that one mouth. `None` where one of them is in `not`, an edge is `asked`,
/// it has no mouth or a second one, or one is not told.
///
/// # Errors
///
/// A spent budget and a stop.
fn hole(
    body: &Brep,
    seed: FaceId,
    not: impl Fn(FaceId) -> bool,
    asked: &BTreeSet<EdgeId>,
    walk: &mut Walk<'_>,
) -> Result<Option<(FaceId, Alone)>, InsertError> {
    let mut faces = BTreeSet::from([seed]);
    let mut front = vec![seed];
    let mut mouth: Option<(FaceId, BTreeSet<EdgeId>)> = None;
    while let Some(f) = front.pop() {
        walk.step()?;
        if not(f) {
            return Ok(None);
        }
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        for u in face.uses() {
            walk.step()?;
            let e = u.edge();
            if asked.contains(&e.id()) {
                return Ok(None);
            }
            for fin in e.fins() {
                walk.step()?;
                let g = fin.face;
                let known =
                    |(m, rim): &(FaceId, BTreeSet<EdgeId>)| *m == g && rim.contains(&e.id());
                if faces.contains(&g) || mouth.as_ref().is_some_and(known) {
                    continue;
                }
                match hole_in(body, g, e.id(), walk)? {
                    Some((true, l)) if mouth.is_none() => {
                        let mut rim = BTreeSet::new();
                        for u in l.uses() {
                            walk.step()?;
                            rim.insert(u.edge().id());
                        }
                        mouth = Some((g, rim));
                    }
                    Some((false, _)) => {
                        faces.insert(g);
                        front.push(g);
                    }
                    _ => return Ok(None),
                }
            }
        }
    }
    let Some((on, rim)) = mouth.filter(|(on, _)| !faces.contains(on) && !not(*on)) else {
        return Ok(None);
    };
    let Some(face) = body.face(on) else {
        return Ok(None);
    };
    let mut at = None;
    for (i, l) in face.loops().enumerate() {
        walk.step()?;
        if (l.uses().next()).is_some_and(|u| rim.contains(&u.edge().id())) {
            at = Some(i);
        }
    }
    let Some(at) = at else {
        return Ok(None);
    };
    Ok(alone::of(body, (on, at), faces, walk)?.map(|hole| (on, hole)))
}

/// `body` without the holes that end inside the bosses of `kept`, `None` where there is none.
///
/// # Errors
///
/// [`InsertError::Kept`] where what is left of a hole is not told or a Boolean does not finish; a spent budget
/// and a stop.
pub(super) fn without(
    since: u64,
    body: &Brep,
    asks: &[BlendAsk],
    kept: &Kept,
    cx: &mut Cx<'_>,
) -> Result<Option<Without>, InsertError> {
    let mut done: Option<Without> = None;
    let asked = reading(since, cx, |budget, cx| {
        asked_edges(asks, &mut Walk::new(budget, cx.stop))
    })?;
    loop {
        let at = done.as_ref().map_or(body, |d| &d.body);
        let step = reading(since, cx, |budget, cx| {
            let walk = &mut Walk::new(budget, cx.stop);
            let reached = reached_into(at, kept, walk)?;
            if reached.is_empty() {
                return Ok(None);
            }
            let blended = beside_asked(at, &asked, walk)?;
            let mut holes: Vec<(FaceId, Alone)> = Vec::new();
            let mut taken: BTreeSet<FaceId> = BTreeSet::new();
            for r in &reached {
                for &seed in &r.by {
                    walk.step()?;
                    if taken.contains(&seed) {
                        continue;
                    }
                    let not = |f| r.own.contains(&f) || blended.contains(&f);
                    if let Some((on, one)) = hole(at, seed, not, &asked, walk)? {
                        walk.steps(one.faces.len())?;
                        taken.extend(one.faces.iter().copied());
                        // a step found before the hole it is in goes with that
                        walk.steps(holes.len())?;
                        holes.retain(|(on, _)| !one.faces.contains(on));
                        holes.push((on, one));
                    }
                }
            }
            if holes.is_empty() {
                return Ok(Some((reached, None)));
            }
            let mut tools = Vec::with_capacity(holes.len());
            for (on, one) in &holes {
                let Some((body, changes)) = alone::solid(at, *on, (one, Of::Air), walk, cx)? else {
                    return Err(not_told(*on, one.faces.iter().copied().collect()));
                };
                tools.push((*on, Kit { body, changes }));
            }
            let of: Vec<(FaceId, &Alone)> = holes.iter().map(|(on, one)| (*on, one)).collect();
            let (left, changes) = alone::without(at, &of, walk, cx)?;
            Ok(Some((reached, Some((left, changes, tools)))))
        })?;
        let Some((reached, lifted)) = step else {
            return Ok(done);
        };
        let Some((left, changes, tools)) = lifted else {
            return fill_air(since, body, &asked, &reached, done, cx);
        };
        let (changes, mut cuts) = match done {
            Some(d) => {
                cx.trace.event(Event::Phase("hole.next_step"));
                let changes = reading(since, cx, |budget, cx| {
                    let walk = &mut Walk::new(budget, cx.stop);
                    then_paid(d.changes, changes, &left, walk)
                })?;
                (changes, d.cuts)
            }
            None => (changes, Vec::new()),
        };
        cuts.extend(tools);
        done = Some(Without {
            body: left,
            changes,
            cuts,
        });
    }
}

fn not_told(support: FaceId, sides: Vec<FaceId>) -> InsertError {
    InsertError::Kept {
        face: support,
        cause: KeepError::SidesNotTold { support, sides },
    }
}

/// The solids of `air`, what a boss has that the body does not, that one of the faces `bored` of the boss's own bores
/// bounds, and whether there is another. `changes` are the Boolean's, the body its second operand. What such a
/// bore bounds is open at the boss's top.
///
/// # Errors
///
/// A spent budget and a stop.
fn open_air(
    (air, changes): (&Brep, &Changes),
    bored: &BTreeSet<FaceId>,
    walk: &mut Walk<'_>,
) -> Result<(Vec<RegionId>, bool), InsertError> {
    let mut open = BTreeSet::new();
    for f in air.faces_by(|n| walk.pay(n as u64))? {
        walk.step()?;
        for o in changes.faces.origins(f.id()).into_iter().flatten() {
            walk.step()?;
            if matches!(o, Origin::Operand(from, Entity::Face(x)) if from.raw() == 1 && bored.contains(x))
            {
                open.extend(solids(f));
            }
        }
    }
    let (mut gone, mut closed) = (Vec::new(), false);
    for r in solid_regions(air, walk)? {
        walk.step()?;
        if open.contains(&r) {
            gone.push(r);
        } else {
            closed = true;
        }
    }
    Ok((gone, closed))
}

/// The first of the `asked` edges that `after` has no longer, with the faces beside it on `at`.
///
/// # Errors
///
/// A spent budget and a stop.
fn sealed(
    (at, after): (&Brep, &Brep),
    asked: &BTreeSet<EdgeId>,
    walk: &mut Walk<'_>,
) -> Result<Option<(EdgeId, Vec<FaceId>)>, InsertError> {
    for &edge in asked {
        walk.step()?;
        if after.edge(edge).is_some() {
            continue;
        }
        walk.steps(at.edge(edge).map_or(0, |e| e.fins().len()))?;
        let beside = at.edge(edge).into_iter().flat_map(scx_brep::Edge::fins);
        return Ok(Some((edge, beside.map(|x| x.face).collect())));
    }
    Ok(None)
}

/// The names of the filled `air` in the body's terms: `made` names the boss it was cut from, and the body's own
/// entities came in as the second operand of `cut`.
///
/// # Errors
///
/// A spent budget and a stop.
fn air_named(
    made: Changes,
    cut: Changes,
    air: &Brep,
    walk: &mut Walk<'_>,
) -> Result<Changes, InsertError> {
    then_paid(made, cut, air, walk)?.map_operand_origins_by(
        |_, e, pay| {
            pay(1)?;
            Ok(vec![Origin::of(e).unwrap_or(Origin::Free)])
        },
        |n| walk.steps(n),
    )
}

/// `done`, or `body` where nothing is, with the air inside the bosses `reached` filled that are put back as they
/// stand (module docs).
///
/// # Errors
///
/// As [`without`]'s; [`KeepError::SealedCut`] where an asked edge lies in that air.
fn fill_air(
    since: u64,
    body: &Brep,
    asked: &BTreeSet<EdgeId>,
    reached: &[Reached<'_>],
    mut done: Option<Without>,
    cx: &mut Cx<'_>,
) -> Result<Option<Without>, InsertError> {
    // perf: issue 4047: for a boss whose box a face meets above the support that is not lifted, one Boolean, and
    // two more where that face bounds air inside the boss
    for r in reached {
        let support = r.boss.support;
        let Some(own) = r.boss.column.as_ref().and_then(|c| c.alone.as_ref()) else {
            continue;
        };
        let refuse = |cause: KeepError| InsertError::Kept {
            face: support,
            cause,
        };
        let at = done.as_ref().map_or(body, |d| &d.body);
        // the boss without its own bores, which may go down past its foot
        let (solid, made, bored) = reading(since, cx, |budget, cx| {
            let walk = &mut Walk::new(budget, cx.stop);
            let mut bores: Vec<(FaceId, Alone)> = Vec::new();
            let mut bored = BTreeSet::new();
            if !r.bores.is_empty() {
                at.read_stars_by(|n| walk.steps(n))?;
            }
            for bore in &r.bores {
                walk.step()?;
                let Some(&seed) = bore.faces.first() else {
                    continue;
                };
                let Some(one) = hole(at, seed, |_| false, &BTreeSet::new(), walk)? else {
                    return Err(not_told(support, bore.faces.clone()));
                };
                walk.steps(one.1.faces.len())?;
                bored.extend(one.1.faces.iter().copied());
                bores.push(one);
            }
            let of: Vec<(FaceId, &Alone)> = bores.iter().map(|(on, one)| (*on, one)).collect();
            let plain = if of.is_empty() {
                None
            } else {
                Some(alone::without(at, &of, walk, cx)?.0)
            };
            walk.steps(own.faces.len())?;
            let outer = Alone {
                faces: own.faces.difference(&bored).copied().collect(),
                at: own.at,
            };
            let from = plain.as_ref().unwrap_or(at);
            let solid = alone::solid(from, support, (&outer, Of::Matter), walk, cx)?;
            let solid = solid.ok_or_else(|| not_told(support, r.boss.faces.clone()))?;
            Ok((solid.0, solid.1, bored))
        })?;
        let mut air = op(since, &solid, at, BooleanOp::Subtract, cx)
            .map_err(|e| refuse(KeepError::Boolean(e)))?;
        cx.trace.event(Event::Phase("hole.pick_air"));
        let (open, closed) = reading(since, cx, |budget, cx| {
            let walk = &mut Walk::new(budget, cx.stop);
            open_air((&air.body, &air.changes), &bored, walk)
        })?;
        if !closed {
            continue;
        }
        if !open.is_empty() {
            cx.trace.event(Event::Phase("hole.open_air"));
            air.body = less_solids(since, &air.body, &open, cx)?
                .ok_or_else(|| not_told(support, r.boss.faces.clone()))?;
        }
        let step = op(since, at, &air.body, BooleanOp::Union, cx)
            .map_err(|e| refuse(KeepError::Boolean(e)))?;
        // an edge of the air is gone with it
        let gone = reading(since, cx, |budget, cx| {
            sealed((at, &step.body), asked, &mut Walk::new(budget, cx.stop))
        })?;
        if let Some((edge, cut)) = gone {
            return Err(refuse(KeepError::SealedCut { edge, cut }));
        }
        let (before, mut cuts) = match done {
            Some(d) => (Some(d.changes), d.cuts),
            None => (None, Vec::new()),
        };
        cx.trace.event(Event::Phase("hole.air_names"));
        let (whole, changes) = reading(since, cx, |budget, cx| {
            let walk = &mut Walk::new(budget, cx.stop);
            let free = tool_is_new(step.changes, walk)?;
            let whole = match before {
                Some(first) => then_paid(first, free, &step.body, walk)?,
                None => free,
            };
            Ok((whole, air_named(made, air.changes, &air.body, walk)?))
        })?;
        cuts.push((
            support,
            Kit {
                body: air.body,
                changes,
            },
        ));
        done = Some(Without {
            body: step.body,
            changes: whole,
            cuts,
        });
    }
    Ok(done)
}

/// `asks` blended on the body `on` without its holes, and those cut again, the last taken first. The
/// features are read afresh there.
///
/// # Errors
///
/// As [`super::blend_kept`].
pub(super) fn blend(
    since: u64,
    body: &Brep,
    asks: &[BlendAsk],
    (on, kept): (Without, &Kept),
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let again = reading(since, cx, |budget, cx| {
        ahead(&on.body, asks, opts.wall_foot, budget, cx)
    })?;
    if again.retried.is_some() {
        cx.scratch.owe(scx_num::cert::Owed::PinRetry, None);
    }
    // the holes that stay on it are watched by the blend of the body without its features
    let again = match again.value.kept {
        Some(k) if kept.feet => k.at_feet(),
        k => k,
    };
    let Some(again) = again else {
        let boss = kept.features.first();
        return Err(not_told(
            boss.map_or(FaceId::from_raw(0), |f| f.support),
            boss.map_or_else(Vec::new, |f| f.faces.clone()),
        ));
    };
    let Blended {
        done,
        mut made,
        mut corners,
        ends: _,
    } = kept_in_steps(since, &on.body, asks, &again, opts, cx)?;
    let mut changes = reading(since, cx, |budget, cx| {
        let mut walk = Walk::new(budget, cx.stop);
        (on.changes).then_by(done.changes, &done.body, |o| o, |n| walk.steps(n))
    })?;
    let mut at = done.body;
    for (face, cut) in on.cuts.iter().rev() {
        // perf: issue 4047: one Boolean for each hole, as drilling it last is
        let step =
            op(since, &at, &cut.body, BooleanOp::Subtract, cx).map_err(|e| InsertError::Kept {
                face: *face,
                cause: KeepError::Boolean(e),
            })?;
        changes = reading(since, cx, |budget, cx| {
            let named = |e: Entity, pay: &mut dyn FnMut(usize) -> Result<(), InsertError>| {
                pay(cut.named(e).map_or(1, |os| os.as_slice().len()))?;
                Ok(cut.stands_for(body, e, |e| live(&at, e)))
            };
            carried_over(
                (changes, &mut made, &mut corners),
                (step.changes, &step.body),
                named,
                &mut Walk::new(budget, cx.stop),
            )
        })?;
        at = step.body;
    }
    let changes = reading(since, cx, |budget, cx| {
        named_again(changes, &at, &mut Walk::new(budget, cx.stop))
    })?;
    within_budget(since, cx)?;
    let report = reported(&at, cx.scratch.charged().saturating_sub(since));
    Ok(Blended::new(Done::new(at, changes, report), made, corners))
}

/// `e` where `at` has it still.
fn live(at: &Brep, e: Entity) -> Origin {
    let here = match e {
        Entity::Face(x) => at.face(x).is_some(),
        Entity::Edge(x) => at.edge(x).is_some(),
        Entity::Vertex(x) => at.vertex(x).is_some(),
        _ => false,
    };
    Origin::of(e).filter(|_| here).unwrap_or(Origin::Free)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_boolean::boolean;
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, EntityKind};
    use scx_make::block;
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;

    use super::super::alone::tests::{Read, at_every_unit, many_sided, prism};
    use super::*;
    use crate::Size;

    /// The slab of [`many_sided`], its post of `n` sides, with a hole of as many sides from below that ends
    /// inside the post, and the slab's bottom.
    fn drilled(n: u32) -> (Brep, FaceId) {
        let (body, _) = many_sided(n);
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let tool = prism(n, 0.8, -5.0, 6.0);
        let cut = boolean(&body, &tool, BooleanOp::Subtract, &mut plain.cx(&doc));
        let body = cut.unwrap().body;
        let low = |f: &scx_brep::Face<'_>| f.bounding_box().unwrap().max().z < -3.0;
        let bottom = body.faces().find(low).unwrap().id();
        (body, bottom)
    }

    /// A hole of many sides is found by any of its faces and copied as a solid; the read ends where it is
    /// stopped or spent, and its work grows as the hole does.
    #[test]
    fn a_hole_is_found_by_any_face_and_paid_for() {
        let free = Stop::new();
        let find = |body: &Brep, seed: FaceId, walk: &mut Walk<'_>| {
            hole(body, seed, |_| false, &BTreeSet::new(), walk)
        };
        let mut work = Vec::new();
        for n in [25, 100] {
            let (body, bottom) = drilled(n);
            let mut budget = Budget::unlimited();
            let walk = &mut Walk::new(&mut budget, &free);
            let rim = body.face(bottom).unwrap().loops().nth(1).unwrap();
            let mut beside = rim.uses().next().unwrap().edge().fins();
            let seed = beside.find(|f| f.face != bottom).unwrap().face;
            let (on, found) = find(&body, seed, walk).unwrap().unwrap();
            assert_eq!((on, found.faces.len()), (bottom, n as usize + 1));
            for &other in &found.faces {
                let (at, same) = find(&body, other, walk).unwrap().unwrap();
                assert_eq!((at, &same.faces), (on, &found.faces));
            }
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let made = alone::solid(&body, on, (&found, Of::Air), walk, &plain.cx(&doc));
            assert_eq!(made.unwrap().unwrap().0.faces().count(), n as usize + 2);
            let read: Read<'_> = &|w| find(&body, seed, w).map(drop);
            work.push(at_every_unit(read));
        }
        assert!(2 * work[0] < work[1] && work[1] < 8 * work[0], "{work:?}");
    }

    /// [`drilled`] with a wall behind the post, its bottom, and what a round of 7 along the wall's foot keeps.
    fn under_a_fill(n: u32) -> (Brep, FaceId, Kept) {
        let mm = Length::from_mm;
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let (body, bottom) = drilled(n);
        let at = Frame::new(Point3::new(0.0, 8.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let wall = block(&at, [10.0, 2.0, 11.0].map(mm), &mut plain.cx(&doc)).unwrap();
        let step = boolean(&body, &wall.body, BooleanOp::Union, &mut plain.cx(&doc));
        let body = step.unwrap().body;
        let foot = body.edges().find(|e| {
            let on = |v: &scx_brep::Vertex<'_>| v.point().y == 8.0 && v.point().z == 0.0;
            on(&e.start()) && on(&e.end())
        });
        let asks = [BlendAsk {
            edges: vec![foot.unwrap().id()],
            size: Size::Radius(mm(7.0)),
            section: scx_surface::blend::Section::Circle,
        }];
        let cx = &mut plain.cx(&doc);
        let kept = ahead(&body, &asks, crate::WallFoot::Stop, &mut cx.budget(), cx);
        let kept = kept.unwrap().value.kept.unwrap();
        (body, bottom, kept)
    }

    /// `body` with a far block after it, `gap` slots of each kind left empty before and `end` after the block's.
    fn gapped(body: &Brep, [gap, end]: [u32; 2]) -> Brep {
        let doc = Document::default();
        let at = Frame::new(Point3::new(500.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let size = [1.0; 3].map(Length::from_mm);
        let far = block(&at, size, &mut PlainCx::new().cx(&doc)).unwrap().body;
        let mut draft = body.edit();
        for kind in [EntityKind::Face, EntityKind::Region] {
            draft.skip(kind, gap).unwrap();
        }
        draft.append(&far).unwrap();
        for kind in [EntityKind::Face, EntityKind::Region] {
            draft.skip(kind, end).unwrap();
        }
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// What reaches into a boss under a fill is asked of each face's box, paid for before it is read: with a hole
    /// of 25 and of 100 sides below the boss, the work grows as the faces do.
    #[test]
    fn what_reaches_into_a_boss_is_paid_for() {
        let mut work = Vec::new();
        for n in [25, 100] {
            let (body, bottom, kept) = under_a_fill(n);
            let free = Stop::new();
            let mut budget = Budget::unlimited();
            let found = reached_into(&body, &kept, &mut Walk::new(&mut budget, &free));
            let found = found.unwrap();
            assert_eq!(found.len(), 1);
            // the hole's sides and its end, not the slab's bottom
            assert_eq!(found[0].by.len(), n as usize + 1);
            assert!(!found[0].by.contains(&bottom));
            let read: Read<'_> = &|w| reached_into(&body, &kept, w).map(drop);
            work.push(at_every_unit(read));
        }
        assert!(2 * work[0] < work[1] && work[1] < 8 * work[0], "{work:?}");
    }

    /// The slots of deleted faces are paid for in [`reached_into`] itself, a unit for each 16, whether a live face
    /// comes after them or none; a grant that ends among them is spent there and a stop is heard there. The
    /// faces found are the same.
    #[test]
    fn deleted_faces_are_paid_for_before_they_are_passed_over() {
        let (body, _, kept) = under_a_fill(25);
        let mut work = Vec::new();
        let mut by = Vec::new();
        for gaps in [[0, 0], [4096, 0], [0, 4096]] {
            let sparse = gapped(&body, gaps);
            let gap = gaps[0] + gaps[1];
            // the Booleans left empty slots of their own; the far block has six faces
            assert_eq!(sparse.face_slots(), body.face_slots() + 6 + gap as usize);
            let last = sparse.faces().next_back().unwrap().id();
            let ends = last == FaceId::from_raw(sparse.face_slots() as u32 - 1);
            assert_eq!(ends, gaps[1] == 0);
            let free = Stop::new();
            let mut budget = Budget::unlimited();
            let found = reached_into(&sparse, &kept, &mut Walk::new(&mut budget, &free));
            by.push(found.unwrap()[0].by.clone());
            let read: Read<'_> = &|w| reached_into(&sparse, &kept, w).map(drop);
            work.push(at_every_unit(read));
        }
        assert!(by[0] == by[1] && by[0] == by[2]);
        assert_eq!([work[1] - work[0], work[2] - work[0]], [256; 2]);
    }

    /// A slab `z` high and `high` thick, wider than the block of [`parted`].
    fn slab(z: f64, high: f64) -> Brep {
        let doc = Document::default();
        let at = Frame::new(Point3::new(-1.0, -1.0, z), Vec3::Z, Vec3::X).unwrap();
        let size = [12.0, 12.0, high].map(Length::from_mm);
        block(&at, size, &mut PlainCx::new().cx(&doc)).unwrap().body
    }

    /// A block 10 high less a slab at 4 .. 6 and what that did, and the slab's top and bottom.
    fn parted() -> (Brep, Changes, [FaceId; 2]) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let whole = block(&at, [10.0; 3].map(Length::from_mm), &mut plain.cx(&doc));
        let gone = slab(4.0, 2.0);
        let whole = whole.unwrap().body;
        let cut = boolean(&whole, &gone, BooleanOp::Subtract, &mut plain.cx(&doc)).unwrap();
        let flat = [6.0, 4.0].map(|z| {
            let on = |f: &scx_brep::Face<'_>| {
                let b = f.bounding_box().unwrap();
                (b.min().z - z).abs() < 0.5 && (b.max().z - z).abs() < 0.5
            };
            gone.faces().find(on).unwrap().id()
        });
        (cut.body, cut.changes, flat)
    }

    /// Of the air's solids those a bore of the boss bounds are picked and taken out. Both pay for each slot and each
    /// entity first and end at any stop and any short grant; empty slots of faces and regions are paid for.
    #[test]
    fn open_air_is_picked_and_taken_out_for_pay() {
        let (body, changes, [top, bottom]) = parted();
        let free = Stop::new();
        let pick = |air: &Brep, bored: &[FaceId], walk: &mut Walk<'_>| {
            open_air((air, &changes), &bored.iter().copied().collect(), walk)
        };
        let found = |bored: &[FaceId]| {
            let mut budget = Budget::unlimited();
            pick(&body, bored, &mut Walk::new(&mut budget, &free)).unwrap()
        };
        let (open, closed) = found(&[top]);
        assert_eq!((open.len(), closed), (1, true));
        assert_eq!(found(&[bottom]).0.len(), 1);
        assert_ne!(found(&[bottom]).0, open);
        assert_eq!(
            found(&[top, bottom]),
            (vec![open[0], found(&[bottom]).0[0]], false)
        );
        assert_eq!(found(&[]), (Vec::new(), true));

        let mut work = Vec::new();
        for gaps in [[0, 0], [4096, 0], [0, 4096]] {
            let air = gapped(&body, gaps);
            work.push(at_every_unit(&|w| pick(&air, &[top], w).map(drop)));
        }
        // each slot of the two tables
        assert_eq!([work[1] - work[0], work[2] - work[0]], [512; 2]);

        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let less =
            |w: &mut Walk<'_>| crate::carry_on::without(&body, &open, &mut |n| w.steps(n), &cx);
        let mut budget = Budget::unlimited();
        let left = less(&mut Walk::new(&mut budget, &free)).unwrap().unwrap();
        assert_eq!((left.faces().len(), left.edges().len()), (6, 12));
        assert_eq!(left.vertices().len(), 8);
        assert!(left.bounding_box().unwrap().max().z < 5.0);
        at_every_unit(&|w| less(w).map(drop));
    }

    /// Two steps' histories put together, the air's names and the look for the asked edges: each pays for
    /// what it reads and ends at any stop and any short grant.
    #[test]
    fn what_is_put_together_is_paid_for() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let (body, first, _) = parted();
        let more = slab(8.0, 1.0);
        let next = boolean(&body, &more, BooleanOp::Subtract, &mut plain.cx(&doc)).unwrap();
        let (after, next) = (next.body, next.changes);
        at_every_unit(&|w| then_paid(first.clone(), next.clone(), &after, w).map(drop));
        at_every_unit(&|w| air_named(first.clone(), next.clone(), &after, w).map(drop));
        at_every_unit(&|w| tool_is_new(next.clone(), w).map(drop));

        let edges: BTreeSet<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
        let free = Stop::new();
        let mut budget = Budget::unlimited();
        let walk = &mut Walk::new(&mut budget, &free);
        assert_eq!(sealed((&body, &body), &edges, walk).unwrap(), None);
        let one = solid_regions(&body, walk).unwrap()[0];
        let left = crate::carry_on::without(&body, &[one], &mut |_| Ok(()), &plain.cx(&doc));
        let left = left.unwrap().unwrap();
        let (gone, beside) = sealed((&body, &left), &edges, walk).unwrap().unwrap();
        let first_gone = edges.iter().find(|&&e| left.edge(e).is_none());
        assert_eq!((Some(&gone), beside.len()), (first_gone, 2));
        at_every_unit(&|w| sealed((&body, &left), &edges, w).map(drop));
        at_every_unit(&|w| beside_asked(&body, &edges, w).map(drop));
    }
}
