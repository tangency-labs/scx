// Written for solidcorex. Apache-2.0.
//! A boss that stands over an edge (issue 2651, row `PF12020`): an inward shell of a body with a pin,
//! a bar or a block joined to it across one of its edges, the part past the edge standing clear.
//!
//! The boss `P` meets two faces of the body: the top `T` it stands on, and the wall `W` of a pocket, or
//! the body's own side, that `T` ends at. Its foot is concave. Where the wall is more than half of
//! what the boss reaches over the edge, the moved side of `P` no longer comes to the moved `W`, the edge
//! they share has no offset, and the faces' offset is refused ([`OffsetError`]'s change of topology).
//!
//! **The parts.** Let `A` be the body with the faces of `P` deleted, and `B` what that took away, by
//! the Boolean, with the faces that lie on `A` deleted from it, so that its own faces run on and
//! close it. The body is `A` and `B` together, which the Boolean shows: `A` was made less than the body,
//! and `B` has nothing outside it.
//!
//! **The terms.** Near the foot the body is what lies inside, for each concave edge of the foot, one of
//! the two faces that meet there, and inside every other face. Written out, it is a union of terms:
//! each keeps, of the faces along the foot, at least one at every edge, and no more than it needs.
//! `A` is the term that keeps only its own, `B` the one that keeps only `P`'s. The others are mixed: a
//! pin's side and the pocket's wall, without the pin's underside and without the top. Every term moved
//! in by the wall, face by face, gives what the moved faces bound: the union of the moved terms, in
//! which moved faces run into each other at the foot as an offset's do at a concave edge. A mixed term
//! is made as `A` and `B` each with the faces that the term does not keep moved out of the way, both
//! moved in, and what they have in common.
//!
//! **What it may not do.** Every term is asked, by the Boolean, to lie in the body before it is moved.
//! Where the offset then moves each face in by the wall and out nowhere, which is the offset's to keep and
//! not asked again here, the cavity leaves the wall. It is too small where a term is left out. One that
//! cannot be made declines the split; one is passed over only by the rule below.
//!
//! **A term passed over.** A term that keeps the plane face `a` of `A` holds, moved, nothing further in
//! than `d - 2 wall`, where `d` is the furthest that the term's `B` lies inside `a`'s plane: a ball of the
//! wall's radius round a point of the moved `B` lies in `B`, so the point is at least the wall further out
//! than `d`, and it has to be the wall inside `a`. Where the boss stands over a pocket's corner, two walls
//! of one hollow, what is outside the one may be inside the other, and both have to leave nothing. In
//! the same way a part of the width `d` along some direction holds a hollow at most `d - 2 wall` wide. The
//! extents are those of the edges, every face being ruled, and the directions those of the part's own
//! faces. They are read from a point of the part, and the rounding of the coordinates is added to `d`
//! ([`Span::most`]). A term is passed over where `d - 2 wall`, so read, is less than the resolution:
//! it is then empty, or a hollow thinner than the resolution everywhere, which is not made. One exactly as
//! thick is made. Where more is left than rounding, it is said (`FeatureRemoved`) and recorded.
//!
//! **A round face over the edge.** A pin's one side meets both `T` and `W`. Where it reaches no more than
//! twice the wall past `W`, its moved side does not come to the moved `W`. If the piece of `W` that the pin
//! covers is wider than twice the wall both ways, a hollow would still run through it from the pin into the
//! body, and the moved faces say nothing of how it would end beside the pin. Along a round pin it is made
//! (**The way through**); any other such shell is declined. The reach is read at both ends of the covered piece, along the pin's axis and the wall further, so a pin that
//! leans and would meet the moved `W` only far away does not count as meeting it, and neither does one
//! that meets it for a part of the way. Of the planes a round side meets, the one that lies most
//! across its axis is not asked, if the boss passes through it whole: the way through that one is the
//! others' too. This is a rule on extents, no proof that nothing else runs through.
//!
//! **The way through.** Beside the pin the way is rounded about the two lines where the pin's side leaves `W`,
//! so that the full wall stands there and nothing more ([`way`]). It is made for a cylinder with both
//! ends square to its axis and `W` along the axis, over one wall or over the corner of two; `T` may lie at
//! any other angle that the pin goes through whole beside the way. Where the pin's seam lies on one of the
//! two lines it is turned away first ([`turned_away`]), and the way is declined where it does not turn.
//!
//! **Several bosses** are taken off one after another until what is left can be moved in, then put back in
//! turn. One whose parts cannot be made is passed over for the next; once one is off, no other order is tried.
//!
//! **Where.** Only where the faces' offset was refused and every other route declined. A boss is a set
//! of faces that only concave edges join to the rest, two faces of which it meets. A boss that stands
//! on the floor of the pocket as well, or on nothing but a face it cannot be closed without, is not
//! read here.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Removal, Removed, Report, Warning, WarningKind};
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, Origin, Use, VertexId};
use scx_local::Deleted;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::bosses::{concave_all_along, joined, on_face, within};
use crate::error::{OffsetDefect, OffsetError};
use crate::features::{came_of, kept};
use crate::join::{Join, Offset, counted, offset_faces_opened};
use crate::seams::{Cleared, clear_features, wraps};
use crate::shell::{collapses, offset_origins, operands_as};
use crate::terms::{pay, pay_trims};
use crate::thin::{outward_plane, thin_pins};

use way::{Site, Way, seam_on_corner, upright};

mod way;

/// The most faces of a boss along its foot of which every choice is read (`2^6` terms at most).
const MAX_SIDES: usize = 6;

/// The ids of a table of `slots`, those of deleted records too: a walk pays for each before it looks it up.
fn ids(slots: usize) -> impl Iterator<Item = u32> {
    (0..slots).map_while(|i| u32::try_from(i).ok())
}

/// The cavity of `body` moved in by `wall`, open through `opened`, where a boss of it stands over an
/// edge (module docs). `None` where there is none, or a step refuses.
///
/// All of it is on `budget`. Where nothing is made its work is noted in the scratch, as no report
/// carries it.
///
/// # Errors
///
/// [`OffsetError::Stopped`], an exhausted budget and a defect from any step.
// perf: only on a shell already refused: every edge is asked once whether it is concave, and each boss
// found costs two deletions, up to six Booleans and an offset for each term.
pub(crate) fn cavity(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    wall: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let before = budget.used();
    let made = split_off(body, opened, wall, budget, cx);
    let work = budget.used().saturating_sub(before);
    match made {
        Ok(Some(mut made)) => {
            made.report = Report {
                work,
                ..made.report
            };
            Ok(Some(made))
        }
        declined => {
            cx.scratch.note_unreported(work);
            declined
        }
    }
}

/// [`cavity`], its work left on `budget` alone.
fn split_off(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    wall: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let made = bosses(body, budget, cx.stop).and_then(|found| {
        let Some(turned) = turned_away(body, &found, opened, wall, budget, cx)? else {
            return taken_apart(body, found, opened, wall, budget, cx);
        };
        let found = bosses(&turned.body, budget, cx.stop)?;
        let made = taken_apart(&turned.body, found, opened, wall, budget, cx)?;
        Ok(made.map(|made| {
            let changes = turned.changes().clone();
            let changes = changes.then(made.changes, &made.body, |o| o);
            Done::new(made.body, changes, made.report)
        }))
    });
    match made {
        Err(e) => kept(e),
        made => made,
    }
}

/// Whether the seam of the upright `boss` lies on a corner line of its foot where a way may be needed beside it:
/// where a hollow runs through, where the moved side touches the moved wall but for rounding, and over
/// a corner, which the look beforehand does not read.
fn seam_in_the_way(
    body: &Brep,
    boss: &Boss,
    through: bool,
    wall: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let near = wall + body.resolution().zone().mm();
    let asked =
        through || boss.edges.len() > 2 || runs_through_beforehand(body, boss, near, budget, stop)?;
    Ok(asked && seam_on_corner(body, boss, budget, stop)?)
}

/// `body` with its seams turned off the corners of its faces' rims ([`clear_features`]), where the seam of one of its
/// bosses `found` is in the way; `None` where none is, or it does not turn. A seam of an open face stays, as the body keeps
/// that face.
fn turned_away(
    body: &Brep,
    found: &[Boss],
    opened: &BTreeSet<FaceId>,
    wall: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Cleared>, OffsetError> {
    for boss in found {
        if !upright(body, boss, budget, cx.stop)? {
            continue;
        }
        let through = runs_through_beforehand(body, boss, wall, budget, cx.stop)?;
        if !seam_in_the_way(body, boss, through, wall, budget, cx.stop)? {
            continue;
        }
        pay(budget, cx.stop, opened.len())?;
        if opened.iter().any(|&f| body.face(f).is_some_and(wraps)) {
            return Ok(None);
        }
        pay(budget, cx.stop, body.face_slots() + body.edge_slots())?;
        return Ok(clear_features(body, cx));
    }
    Ok(None)
}

/// What was taken off a body: a boss, or thin pins, which hold nothing.
struct Level {
    /// What is left.
    rest: Brep,
    /// The deletion.
    before: Done<Offset>,
    /// The boss, to be put back.
    boss: Option<Parted>,
}

/// Bosses over an edge taken off `body` one after another until what is left can be moved in, and then
/// put back in turn (module docs, **Several bosses**).
fn taken_apart(
    body: &Brep,
    found: Vec<Boss>,
    opened: &BTreeSet<FaceId>,
    wall: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let mut levels: Vec<Level> = Vec::new();
    let mut found = Some(found);
    let mut made = loop {
        let at = levels.last().map_or(body, |l| &l.rest);
        if !levels.is_empty() {
            match plainly(at, opened, wall, &BTreeSet::new(), 0.0, budget, cx)? {
                Ok(made) => break made,
                Err(e) if !splits(&e) => return Err(e),
                Err(_) => {}
            }
            if let Some(left) = unpinned(at, opened, wall, budget, cx)? {
                levels.push(left);
                continue;
            }
        }
        let found = match found.take() {
            Some(found) => found,
            None => bosses(at, budget, cx.stop)?,
        };
        let Some(next) = parted(at, found, opened, wall, budget, cx)? else {
            return Ok(None);
        };
        levels.push(next);
    };
    let mut films = Vec::new();
    while let Some(Level { rest, before, boss }) = levels.pop() {
        made = before.then(made);
        let Some(boss) = boss else { continue };
        let body = levels.last().map_or(body, |l| &l.rest);
        let Some(whole) = boss.put_back(body, &rest, opened, wall, made, &mut films, budget, cx)?
        else {
            return Ok(None);
        };
        made = whole;
    }
    if !films.is_empty() {
        pay(budget, cx.stop, films.len())?;
        let mut draft = made.body.edit();
        for (face, film) in films {
            draft.note_removed(film);
            made.report.warnings.push(Warning {
                entity: Entity::Face(face),
                kind: WarningKind::FeatureRemoved { how: film.how },
            });
        }
        made.report.warnings.sort();
        made.report.warnings.dedup();
        // Only the records change, so the changes stand as they are.
        made.body = draft
            .finish(cx.doc)
            .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?
            .0;
    }
    Ok(Some(made))
}

/// The first of the bosses `found` of `body` over an edge that can be told apart, taken off.
fn parted(
    body: &Brep,
    found: Vec<Boss>,
    opened: &BTreeSet<FaceId>,
    wall: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Level>, OffsetError> {
    for boss in found {
        let level = match apart(body, boss, opened, wall, budget, cx) {
            Err(e) => kept(e)?,
            Ok(level) => level,
        };
        if level.is_some() {
            return Ok(level);
        }
    }
    Ok(None)
}

/// `body` without its thin pins, which hold nothing ([`crate::thin`]); `None` where it has none.
fn unpinned(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    wall: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Level>, OffsetError> {
    let thin = thin_pins(body, opened, Length::from_mm(-wall), budget, cx)?;
    if thin.is_empty() {
        return Ok(None);
    }
    let left = without(body, &thin.into_iter().collect(), budget, cx)?;
    Ok(Some(Level {
        rest: left.body.clone(),
        before: left.kind(),
        boss: None,
    }))
}

/// Whether a part refused so may still be moved in once a boss of it is off.
fn splits(e: &OffsetError) -> bool {
    e.changes_topology() || collapses(e)
}

/// `part` with its faces moved in by the wall, those of `out` out by `far` instead, open through the
/// open faces that are not among them.
fn plainly(
    part: &Brep,
    opened: &BTreeSet<FaceId>,
    wall: f64,
    out: &BTreeSet<FaceId>,
    far: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Result<Done<Offset>, OffsetError>, OffsetError> {
    let mut open = BTreeSet::new();
    let mut asks = Vec::new();
    for f in ids(part.face_slots()).map(FaceId::from_raw) {
        pay(budget, cx.stop, 1)?;
        if part.face(f).is_none() {
            continue;
        }
        if out.contains(&f) {
            asks.push((f, Length::from_mm(far)));
        } else if opened.contains(&f) {
            open.insert(f);
        } else {
            asks.push((f, Length::from_mm(-wall)));
        }
    }
    let made = |cx: &mut Cx<'_>| {
        let made = offset_faces_opened(part, &asks, &open, Join::Extend, cx)?;
        crate::apex::capped(part, &asks, Join::Extend, made.done, cx)
    };
    counted(budget, cx, made, |d| Some(&d.report))
}

/// A boss over an edge: its faces, and each edge of its foot as its own face there and the body's.
struct Boss {
    faces: BTreeSet<FaceId>,
    foot: BTreeSet<(FaceId, FaceId)>,
    /// The edges of the foot on each face of the body there.
    edges: BTreeMap<FaceId, Vec<EdgeId>>,
}

/// The bosses of `body` over an edge, those of fewest faces first. Every id of a face or an
/// edge takes a unit, a deleted one's too, and every look at an edge what it spends.
fn bosses(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Vec<Boss>, OffsetError> {
    // The faces that an edge other than a concave one joins, and the concave edges between the rest.
    let mut beside: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    let mut concave: Vec<(EdgeId, [FaceId; 2])> = Vec::new();
    for f in ids(body.face_slots()).map(FaceId::from_raw) {
        pay(budget, stop, 1)?;
        if body.face(f).is_some() {
            beside.insert(f, Vec::new());
        }
    }
    for e in ids(body.edge_slots()).map(EdgeId::from_raw) {
        pay(budget, stop, 1)?;
        let Some(e) = body.edge(e) else { continue };
        let mut fins = e.fins().map(|x| x.face);
        let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
            return Ok(Vec::new());
        };
        if a == b {
            continue;
        }
        if concave_all_along(body, &BTreeSet::from([e.id()]), budget, stop)? {
            concave.push((e.id(), [a, b]));
        } else {
            beside.entry(a).or_default().push(b);
            beside.entry(b).or_default().push(a);
        }
    }
    if concave.is_empty() {
        return Ok(Vec::new());
    }
    let (set_of, sets) = flooded(&beside, budget, stop)?;
    pay(budget, stop, sets.len())?;
    let mut feet: Vec<BTreeSet<(FaceId, FaceId)>> = vec![BTreeSet::new(); sets.len()];
    let mut on: Vec<BTreeMap<FaceId, Vec<EdgeId>>> = vec![BTreeMap::new(); sets.len()];
    for (e, [a, b]) in concave {
        pay(budget, stop, 1)?;
        let (Some(&i), Some(&j)) = (set_of.get(&a), set_of.get(&b)) else {
            continue;
        };
        if i != j {
            for (at, own, other) in [(i, a, b), (j, b, a)] {
                if let (Some(foot), Some(on)) = (feet.get_mut(at), on.get_mut(at)) {
                    foot.insert((own, other));
                    on.entry(other).or_default().push(e);
                }
            }
        }
    }
    let largest = sets.iter().map(BTreeSet::len).max().unwrap_or(0);
    let mut found = Vec::new();
    for ((faces, foot), edges) in sets.into_iter().zip(feet).zip(on) {
        pay(budget, stop, 1 + foot.len())?;
        // Two faces of one set of the rest: the edge the boss stands over is theirs. A set of one
        // plane face bounds nothing with what is left (a pocket's floor), and the largest set is the body.
        let mut met: BTreeMap<usize, BTreeSet<FaceId>> = BTreeMap::new();
        for (_, other) in &foot {
            if let Some(&of) = set_of.get(other) {
                met.entry(of).or_default().insert(*other);
            }
        }
        if faces.len() > 1 && faces.len() < largest && met.values().any(|on| on.len() > 1) {
            found.push(Boss { faces, foot, edges });
        }
    }
    pay(budget, stop, found.len())?;
    found.sort_by_key(|b| b.faces.len());
    Ok(found)
}

/// Which set of faces each face is in, and the sets.
type Flooded = (BTreeMap<FaceId, usize>, Vec<BTreeSet<FaceId>>);

/// The sets of the faces that `beside` joins, and which of them each face is in. Every link takes a unit.
fn flooded(
    beside: &BTreeMap<FaceId, Vec<FaceId>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Flooded, OffsetError> {
    let mut set_of: BTreeMap<FaceId, usize> = BTreeMap::new();
    let mut sets: Vec<BTreeSet<FaceId>> = Vec::new();
    for &f in beside.keys() {
        pay(budget, stop, 1)?;
        if set_of.contains_key(&f) {
            continue;
        }
        let of = sets.len();
        let mut set = BTreeSet::from([f]);
        set_of.insert(f, of);
        let mut stack = vec![f];
        while let Some(g) = stack.pop() {
            for &n in beside.get(&g).into_iter().flatten() {
                pay(budget, stop, 1)?;
                if set.insert(n) {
                    set_of.insert(n, of);
                    stack.push(n);
                }
            }
        }
        sets.push(set);
    }
    Ok((set_of, sets))
}

/// Which of the sets of faces that concave edges join each face of `rest` is in: the walls round a pocket
/// are one. What lies inside any of a set's faces may be material. Every id of a face or an edge
/// takes a unit, and every look at an edge what it spends.
fn hollows(
    rest: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, usize>, OffsetError> {
    let mut beside: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for f in ids(rest.face_slots()).map(FaceId::from_raw) {
        pay(budget, stop, 1)?;
        if rest.face(f).is_some() {
            beside.insert(f, Vec::new());
        }
    }
    for e in ids(rest.edge_slots()).map(EdgeId::from_raw) {
        pay(budget, stop, 1)?;
        let Some(e) = rest.edge(e) else { continue };
        let mut fins = e.fins().map(|x| x.face);
        if let (Some(a), Some(b)) = (fins.next(), fins.next())
            && a != b
            && concave_all_along(rest, &BTreeSet::from([e.id()]), budget, stop)?
        {
            beside.entry(a).or_default().push(b);
            beside.entry(b).or_default().push(a);
        }
    }
    Ok(flooded(&beside, budget, stop)?.0)
}

/// The faces that a term keeps of those along the foot: the boss's and the rest's.
type Term = (BTreeSet<FaceId>, BTreeSet<FaceId>);

/// The mixed terms of `foot` (module docs): each keeps one face at every edge, some of the boss's and
/// some of the rest's, and none it can do without. `None` where there are too many to read.
/// Each choice takes a unit for every edge of the foot and face of the boss there, before it is read.
fn mixed(
    foot: &BTreeSet<(FaceId, FaceId)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BTreeSet<Term>>, OffsetError> {
    pay(budget, stop, foot.len())?;
    let own: BTreeSet<FaceId> = foot.iter().map(|x| x.0).collect();
    if own.len() > MAX_SIDES {
        return Ok(None);
    }
    let mut terms = BTreeSet::new();
    for mask in 0..1_u32 << own.len() {
        pay(budget, stop, foot.len().saturating_mul(1 + own.len()))?;
        let mine: BTreeSet<FaceId> = (own.iter().enumerate())
            .filter(|(i, _)| mask >> i & 1 == 1)
            .map(|(_, &f)| f)
            .collect();
        let rest: BTreeSet<FaceId> = (foot.iter())
            .filter(|(p, _)| !mine.contains(p))
            .map(|x| x.1)
            .collect();
        let needed = |p: &FaceId| foot.iter().any(|(q, a)| p == q && !rest.contains(a));
        if !mine.is_empty() && !rest.is_empty() && mine.iter().all(needed) {
            terms.insert((mine, rest));
        }
    }
    Ok(Some(terms))
}

/// A boss made apart from the rest of its body (module docs).
struct Parted {
    boss: Boss,
    terms: BTreeSet<Term>,
    /// The boss by itself, its own faces run on until they close it.
    alone: Brep,
    /// The [`hollows`] of the rest.
    hollow_of: BTreeMap<FaceId, usize>,
    /// The way between its hollow and the rest's, where the moved faces do not say how it ends.
    way: Option<Way>,
    /// What the steps said.
    read: Report<Offset>,
}

/// `body` with `boss` made apart (module docs). `None` where the two parts are not the body, there are too
/// many terms, or a hollow would run through where the moved faces do not say how.
///
/// # Errors
///
/// Those of the steps.
fn apart(
    body: &Brep,
    boss: Boss,
    opened: &BTreeSet<FaceId>,
    wall: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Level>, OffsetError> {
    let Some(terms) = mixed(&boss.foot, budget, cx.stop)? else {
        return Ok(None);
    };
    let through = runs_through_beforehand(body, &boss, wall, budget, cx.stop)?;
    let upright = upright(body, &boss, budget, cx.stop)?;
    if through && !upright {
        return Ok(None);
    }
    if upright && seam_in_the_way(body, &boss, through, wall, budget, cx.stop)? {
        return Ok(None);
    }
    let rest = without(body, &boss.faces, budget, cx)?;
    let mut read = Report::empty(0);
    if !within(&rest.body, body, &mut read, budget, cx)? {
        return Ok(None);
    }
    let took = joined(body, &rest.body, BooleanOp::Subtract, budget, cx)?;
    // What came of the rest's faces, with those: the boss itself keeps the body's.
    let mut caps: BTreeSet<FaceId> = BTreeSet::new();
    let mut windows: Vec<(FaceId, FaceId)> = Vec::new();
    for f in ids(took.body.face_slots()).map(FaceId::from_raw) {
        pay(budget, cx.stop, 1)?;
        if took.body.face(f).is_none() {
            continue;
        }
        let mut of = came_of(&took.changes, f);
        loop {
            pay(budget, cx.stop, 1)?;
            match of.next() {
                Some(Origin::Operand(_, Entity::Face(a))) => {
                    windows.push((a, f));
                    caps.insert(f);
                }
                Some(_) => {}
                None => break,
            }
        }
    }
    if caps.is_empty() {
        return Ok(None);
    }
    read.extend(took.report.kind());
    let alone = without(&took.body, &caps, budget, cx)?;
    if !within(&alone.body, body, &mut read, budget, cx)? {
        return Ok(None);
    }
    read.extend(alone.report.kind());
    let hollow_of = hollows(&rest.body, budget, cx.stop)?;
    let mut seen: Vec<Window<'_>> = Vec::new();
    for (a, f) in windows {
        let mut edges = Vec::new();
        for u in took.body.face(f).into_iter().flat_map(Face::uses) {
            pay(budget, cx.stop, 1)?;
            edges.push(Use::edge(u));
        }
        seen.push(Window { on: a, edges });
    }
    let sides = Sides {
        boss: &boss,
        own: &alone.body,
        rest: &rest.body,
        hollow_of: Some(&hollow_of),
        wall,
    };
    // Over a corner of the body each window alone may be narrow and the two together wide, so a way is looked for first.
    let site = Site {
        body,
        boss: &boss,
        alone: &alone.body,
        rest: &rest.body,
        opened,
        wall,
    };
    let way = site.way(budget, cx.stop)?;
    if way.is_none() && sides.runs_through(&seen, budget, cx.stop)? {
        return Ok(None);
    }
    Ok(Some(Level {
        rest: rest.body.clone(),
        before: rest.kind(),
        boss: Some(Parted {
            boss,
            terms,
            alone: alone.body,
            hollow_of,
            way,
            read,
        }),
    }))
}

impl Parted {
    /// The cavity of `body`, whose boss this is, from `whole`, that of `rest`: the boss's own hollow and
    /// the mixed terms' united with it. `None` where a term cannot be told or made, or some of a face
    /// that was moved out of the way is left. What is thinner than the resolution and so not made
    /// goes to `films`, each with a face of `body` beside it.
    ///
    /// # Errors
    ///
    /// Those of the steps.
    fn put_back(
        self,
        body: &Brep,
        rest_body: &Brep,
        opened: &BTreeSet<FaceId>,
        wall: f64,
        whole: Done<Offset>,
        films: &mut Vec<(FaceId, Removed)>,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Done<Offset>>, OffsetError> {
        let Self {
            boss,
            terms,
            alone,
            hollow_of,
            way,
            mut read,
        } = self;
        let part = Part {
            opened,
            wall,
            body,
            hollow_of,
        };
        let none = BTreeSet::new();
        let mut made = whole;
        // The way first: a moved side that only touches the moved wall touches it inside the way.
        if let Some(way) = way {
            let Some(both) = way.joined_to(&made.body, budget, cx)? else {
                return Ok(None);
            };
            made = made.then(both);
        }
        // A narrow boss holds nothing of its own. A mixed term still may: each is asked below.
        let left = part.narrow(&alone, budget, cx.stop)?;
        if let (Left::Film(film), Some(&f)) = (left, boss.faces.first()) {
            films.push((f, film));
        }
        if matches!(left, Left::Room) {
            let own = part.moved_in(&alone, &none, 0.0, budget, cx)?;
            let Some(both) = part.united(&made.body, own, &none, budget, cx)? else {
                return Ok(None);
            };
            made = made.then(both);
        }
        let far = 2.0 * wall + size(&alone, budget, cx.stop)?;
        for (mine, others) in &terms {
            pay(budget, cx.stop, boss.foot.len())?;
            let (mut out, mut lifted) = (BTreeSet::new(), BTreeSet::new());
            for &(p, a) in &boss.foot {
                if !mine.contains(&p) {
                    out.insert(p);
                }
                if !others.contains(&a) {
                    lifted.insert(a);
                }
            }
            let reaching = Part::reaching(&alone, &out, far, budget, cx)?;
            read.extend(reaching.report.kind());
            let reaching = &reaching.body;
            let left = match part.narrow(reaching, budget, cx.stop)? {
                Left::Room => part.shut_off(reaching, rest_body, others, budget, cx.stop)?,
                left => left,
            };
            if let (Left::Film(film), Some(&f)) = (left, mine.first()) {
                films.push((f, film));
            }
            if !matches!(left, Left::Room) {
                continue;
            }
            let mut up = 0.0_f64;
            for &a in &lifted {
                let Some(reach) = past(reaching, rest_body, a, budget, cx.stop)? else {
                    return Ok(None);
                };
                up = up.max(reach);
            }
            let up = up + 2.0 * wall;
            // What else stands on the faces moved out of the way is no part of this term, and in their way.
            let mut others_on: BTreeSet<FaceId> = BTreeSet::new();
            for &a in &lifted {
                others_on.extend(on_face(rest_body, a, budget, cx.stop)?);
            }
            for other in bosses(rest_body, budget, cx.stop)? {
                others_on.extend(other.faces);
            }
            let bare;
            let below = if others_on.is_empty() {
                rest_body
            } else {
                bare = without(rest_body, &others_on, budget, cx)?;
                read.extend(bare.report.clone().kind());
                &bare.body
            };
            let open_way = Part::reaching(below, &lifted, up, budget, cx)?;
            let term = joined(&open_way.body, reaching, BooleanOp::Intersect, budget, cx)?;
            if !within(&term.body, body, &mut read, budget, cx)? {
                return Ok(None);
            }
            read.extend(open_way.report.kind());
            read.extend(term.report.kind());
            let a = part.moved_in(below, &lifted, up, budget, cx)?;
            let b = part.moved_in(&alone, &out, far, budget, cx)?;
            let both = joined(&a.body, &b.body, BooleanOp::Intersect, budget, cx)?;
            if both.body.lumps().next().is_none() {
                read.extend(a.report);
                read.extend(b.report);
                read.extend(both.report.kind());
                continue;
            }
            let of = |x: Entity| offset_origins(&b.changes, x);
            let mut both = both;
            both.changes = operands_as(both.changes, of);
            let mut both = a.then(both.kind());
            both.report.extend(b.report);
            let gone: BTreeSet<FaceId> = out.union(&lifted).copied().collect();
            let Some(both) = part.united(&made.body, both, &gone, budget, cx)? else {
                return Ok(None);
            };
            made = made.then(both);
        }
        made.report.extend(read);
        Ok(Some(made))
    }
}

/// What two walls leave between them (module docs, **A term passed over**).
#[derive(Clone, Copy)]
enum Left {
    /// The resolution or more, or it is not told.
    Room,
    /// Nothing but rounding.
    Nothing,
    /// A hollow thinner than the resolution everywhere.
    Film(Removed),
}

/// What the parts are made for.
struct Part<'a> {
    opened: &'a BTreeSet<FaceId>,
    /// The wall, above zero.
    wall: f64,
    /// The body the parts are of.
    body: &'a Brep,
    /// The [`hollows`] of the body without the boss.
    hollow_of: BTreeMap<FaceId, usize>,
}

impl Part<'_> {
    /// `part` moved in ([`plainly`]). Where that is refused and nothing goes out, its thin pins are taken
    /// off, and a boss of its own that stands over an edge is made apart in turn.
    fn moved_in(
        &self,
        part: &Brep,
        out: &BTreeSet<FaceId>,
        far: f64,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Offset>, OffsetError> {
        match plainly(part, self.opened, self.wall, out, far, budget, cx)? {
            Err(e) if out.is_empty() && splits(&e) => {
                let Some(left) = unpinned(part, self.opened, self.wall, budget, cx)? else {
                    return split_off(part, self.opened, self.wall, budget, cx)?.ok_or(e);
                };
                Ok(left
                    .before
                    .then(self.moved_in(&left.rest, out, far, budget, cx)?))
            }
            made => made,
        }
    }

    /// `part` with the faces `out` moved out by `far` and the others where they are.
    fn reaching(
        part: &Brep,
        out: &BTreeSet<FaceId>,
        far: f64,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Offset>, OffsetError> {
        pay(budget, cx.stop, out.len())?;
        let asks: Vec<_> = out.iter().map(|&f| (f, Length::from_mm(far))).collect();
        let made = |cx: &mut Cx<'_>| {
            offset_faces_opened(part, &asks, &BTreeSet::new(), Join::Extend, cx).map(|g| g.done)
        };
        counted(budget, cx, made, |d| Some(&d.report))?
    }

    /// Whether the plane faces of one hollow among `others` of `rest`, moved in, leave nothing of
    /// `reaching`, moved in, or a film (module docs, **A term passed over**): an open
    /// question is [`Left::Room`]. An open face does not move, and an open face of
    /// `reaching` may let the ball out.
    fn shut_off(
        &self,
        reaching: &Brep,
        rest: &Brep,
        others: &BTreeSet<FaceId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Left, OffsetError> {
        for &f in self.opened {
            pay(budget, stop, 1)?;
            if reaching.face(f).is_some() {
                return Ok(Left::Room);
            }
        }
        // Material lies inside any face of a hollow, so each that the term keeps has to leave nothing.
        let mut left: BTreeMap<Option<usize>, Left> = BTreeMap::new();
        for a in others {
            pay(budget, stop, 1)?;
            let film = match rest.face(*a).and_then(outward_plane) {
                Some((o, n)) if !self.opened.contains(a) => {
                    match extent(reaching, n, budget, stop)? {
                        Some(span) => {
                            let (inside, off) = span.inside(o);
                            self.film(reaching, n, inside, off, budget, stop)?
                        }
                        None => Left::Room,
                    }
                }
                _ => Left::Room,
            };
            let hollow = left
                .entry(self.hollow_of.get(a).copied())
                .or_insert(Left::Nothing);
            *hollow = match (*hollow, film) {
                (Left::Room, _) | (_, Left::Room) => Left::Room,
                (Left::Film(x), _) | (_, Left::Film(x)) => Left::Film(x),
                _ => Left::Nothing,
            };
        }
        let shut = left.into_values().find(|x| !matches!(x, Left::Room));
        Ok(shut.unwrap_or(Left::Room))
    }

    /// What `part`, moved in, holds where it is no wider than twice the wall and less than the resolution
    /// along the normal of one of its flat faces or across the axis of a round one, with no open face at
    /// which the way out along it could end (module docs): as [`Self::shut_off`] answers.
    fn narrow(&self, part: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Left, OffsetError> {
        let mut ways: Vec<Vec3> = Vec::new();
        for f in ids(part.face_slots()).map(FaceId::from_raw) {
            pay(budget, stop, 1)?;
            let Some(face) = part.face(f) else { continue };
            if self.opened.contains(&f) {
                return Ok(Left::Room);
            }
            let way = match face.surface() {
                Surface::Plane(p) => p.frame().z().as_vec(),
                Surface::Cylinder(c) => c.frame().z().any_perp().as_vec(),
                Surface::Cone(c) => c.frame().z().any_perp().as_vec(),
                _ => return Ok(Left::Room),
            };
            if ways.len() < MAX_WAYS && !ways.iter().any(|w| w.is_parallel_to(way, EFF_ZERO_RAD)) {
                ways.push(way);
            }
        }
        for way in ways {
            if let Some(span) = extent(part, way, budget, stop)? {
                match self.film(part, way, span.wide(), span.off, budget, stop)? {
                    Left::Room => {}
                    left => return Ok(left),
                }
            }
        }
        Ok(Left::Room)
    }

    /// What is left between two walls of `part` that is `wide` along the unit `way`, but for `off`. The area of a
    /// film is at most `part`'s box in its plane, no way longer than the body.
    fn film(
        &self,
        part: &Brep,
        way: Vec3,
        wide: f64,
        off: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Left, OffsetError> {
        let zone = self.body.resolution().zone().mm();
        let left = wide - 2.0 * self.wall;
        // One exactly as thick as the resolution is made (D190).
        if left + off >= zone {
            return Ok(Left::Room);
        }
        if left <= off {
            return Ok(Left::Nothing);
        }
        let longest = size(self.body, budget, stop)?;
        let mut area = 1.0;
        if let Some(way) = way.normalized() {
            let u = way.any_perp().as_vec();
            for u in [u, way.as_vec().cross(u)] {
                let across = extent(part, u, budget, stop)?.map_or(longest, |s| s.most());
                area *= across.min(longest);
            }
        } else {
            area = longest * longest;
        }
        Ok(Left::Film(Removed {
            how: Removal::Closed,
            area,
            bound: area * zone,
            owed: None,
        }))
    }

    /// `made` with `term`, a part moved in, whose changes are the body's; `None` where some of the offset
    /// of a face of `gone` is left.
    fn united(
        &self,
        made: &Brep,
        term: Done<Offset>,
        gone: &BTreeSet<FaceId>,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Done<Offset>>, OffsetError> {
        let mut both = joined(made, &term.body, BooleanOp::Union, budget, cx)?;
        let of = |x: Entity| offset_origins(&term.changes, x);
        for f in ids(both.body.face_slots()).map(FaceId::from_raw) {
            pay(budget, cx.stop, 1)?;
            if both.body.face(f).is_none() {
                continue;
            }
            let mut made_of = came_of(&both.changes, f);
            loop {
                pay(budget, cx.stop, 1)?;
                let Some(o) = made_of.next() else { break };
                let Origin::Operand(_, x) = o else { continue };
                let away =
                    |o: &Origin| matches!(o, Origin::Offset(Entity::Face(f)) if gone.contains(f));
                if of(x).iter().any(away) {
                    return Ok(None);
                }
            }
        }
        // An edge that only the cut between the two parts made is none of the body's.
        let known = |o: Origin| match o {
            Origin::Offset(Entity::Face(f)) if self.body.face(f).is_none() => Origin::Free,
            Origin::Offset(Entity::Edge(e)) if self.body.edge(e).is_none() => Origin::Free,
            Origin::Offset(Entity::Vertex(v)) if self.body.vertex(v).is_none() => Origin::Free,
            o => o,
        };
        both.changes = operands_as(both.changes, |x| of(x).into_iter().map(known).collect());
        let mut both = both.kind();
        both.report.extend(term.report);
        Ok(Some(both))
    }
}

/// `body` with `faces` deleted, on `budget`.
fn without(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, OffsetError> {
    let faces: Vec<FaceId> = faces.iter().copied().collect();
    let made = |cx: &mut Cx<'_>| scx_local::delete_picks_alone(body, &faces, cx);
    counted(budget, cx, made, |d| Some(&d.report))?.map_err(OffsetError::Local)
}

/// The longest way across `body`'s box. Every id of a face takes a unit, and
/// every trim what it holds.
fn size(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<f64, OffsetError> {
    let mut all: Option<Extent3d> = None;
    for f in ids(body.face_slots()).map(FaceId::from_raw) {
        pay(budget, stop, 1)?;
        let Some(face) = body.face(f) else { continue };
        // The first reading of a box walks the trims.
        pay_trims(face, |n| pay(budget, stop, n))?;
        if let Some(b) = face.bounding_box() {
            all = Some(all.map_or(b, |a| a.union(b)));
        }
    }
    Ok(all.map_or(0.0, |b| (b.max() - b.min()).length()))
}

/// A piece of the skin of the rest that a boss covers, or what is seen of its outline.
struct Window<'a> {
    /// The rest's face.
    on: FaceId,
    edges: Vec<Edge<'a>>,
}

/// A round side of a boss about its axis: at the height `s` over `at` along `axis` its radius is
/// `r + k s`.
#[derive(Clone, Copy)]
struct Round {
    at: Point3,
    axis: Vec3,
    r: f64,
    k: f64,
}

impl Round {
    fn of(surface: &Surface) -> Option<Self> {
        let (frame, r, k) = match surface {
            Surface::Cylinder(c) => (c.frame(), c.radius().mm(), 0.0),
            Surface::Cone(c) => (c.frame(), c.radius().mm(), c.slope_along_z()),
            _ => return None,
        };
        Some(Self {
            at: frame.origin(),
            axis: frame.z().as_vec(),
            r,
            k,
        })
    }

    /// How far the circle at the height `s` lies inside the plane through `o` with the outward normal `n`: the
    /// least and the most of its points.
    fn inside(&self, (o, n): (Point3, Vec3), s: f64) -> [f64; 2] {
        let along = self.axis.dot(n);
        let middle = n.dot(o - self.at) - s * along;
        let half = (self.r + self.k * s).abs() * (1.0 - along * along).max(0.0).sqrt();
        [middle - half, middle + half]
    }

    /// How far a round side has to lie inside a plane for the two, each moved in by `wall`, to meet.
    fn need(&self, wall: f64) -> f64 {
        wall * (1.0 + (1.0 + self.k * self.k).sqrt())
    }
}

/// A boss and the faces it stands on, for the question whether a hollow would run from it into the rest where
/// the moved faces do not say how (module docs, **A round face over the edge**).
struct Sides<'a> {
    boss: &'a Boss,
    /// The boss by itself, or the body it is still part of.
    own: &'a Brep,
    /// The body without it, or the one it is still part of.
    rest: &'a Brep,
    /// The [`hollows`] of the rest; `None` before they are read.
    hollow_of: Option<&'a BTreeMap<FaceId, usize>>,
    wall: f64,
}

/// [`Sides::runs_through`], asked of the body as it is, before anything is cut: where a boss stands on
/// two planes, what it covers of either lies between the ends of its foot there, straight on
/// from one to the other. So the shell keeps the refusal it had. `false` where that is not told
/// yet: [`apart`] asks again with the pieces themselves.
fn runs_through_beforehand(
    body: &Brep,
    boss: &Boss,
    wall: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let mut windows = Vec::new();
    for (&on, edges) in &boss.edges {
        pay(budget, stop, 1 + edges.len())?;
        if windows.len() == 2 || body.face(on).and_then(outward_plane).is_none() {
            return Ok(false);
        }
        // One chain: every place but its two ends is met twice.
        let mut odd: BTreeSet<VertexId> = BTreeSet::new();
        let mut seen = Vec::with_capacity(edges.len());
        for e in edges.iter().filter_map(|&e| body.edge(e)) {
            for v in [e.start().id(), e.end().id()] {
                if !odd.insert(v) {
                    odd.remove(&v);
                }
            }
            seen.push(e);
        }
        if odd.len() > 2 {
            return Ok(false);
        }
        windows.push(Window { on, edges: seen });
    }
    let sides = Sides {
        boss,
        own: body,
        rest: body,
        hollow_of: None,
        wall,
    };
    sides.runs_through(&windows, budget, stop)
}

impl Sides<'_> {
    /// Whether a hollow would run through one of the `windows`, or that is in doubt.
    fn runs_through(
        &self,
        windows: &[Window<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let foot = &self.boss.foot;
        // The round sides, each with the faces it meets.
        let mut rounds: BTreeMap<FaceId, (Round, BTreeSet<FaceId>)> = BTreeMap::new();
        for &(p, a) in foot {
            pay(budget, stop, 1)?;
            match self.own.face(p).map(Face::surface) {
                Some(Surface::Plane(_)) => {}
                Some(s) => {
                    let Some(round) = Round::of(s) else {
                        return Ok(true);
                    };
                    rounds
                        .entry(p)
                        .or_insert((round, BTreeSet::new()))
                        .1
                        .insert(a);
                }
                None => return Ok(true),
            }
        }
        for (round, on) in rounds.values() {
            let across = self.most_across(round, on, budget, stop)?;
            for w in windows {
                pay(budget, stop, 1)?;
                if !on.contains(&w.on) || across == Some(w.on) {
                    continue;
                }
                let walls = |x: &Window<'_>| on.contains(&x.on) && across != Some(x.on);
                let piece = self.piece(w, windows, walls, budget, stop)?;
                if !self.told(round, w, &piece, budget, stop)? {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// The windows in one piece with `w` round corners of the rest, itself first, of those that are `walls`. Before the
    /// boss is by itself they are not known, and it is `w` alone.
    fn piece<'w, 'e>(
        &self,
        w: &'w Window<'e>,
        windows: &'w [Window<'e>],
        walls: impl Fn(&Window<'e>) -> bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<&'w Window<'e>>, OffsetError> {
        let mut piece = vec![w];
        if self.hollow_of.is_none() {
            return Ok(piece);
        }
        let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
        let mut left = Vec::new();
        pay(budget, stop, windows.len() + w.edges.len())?;
        edges.extend(w.edges.iter().map(|e| e.id()));
        for x in windows {
            if !std::ptr::eq(x, w) && walls(x) {
                left.push(x);
            }
        }
        loop {
            let mut apart = Vec::with_capacity(left.len());
            let before = piece.len();
            for x in left {
                pay(budget, stop, 1 + x.edges.len())?;
                if x.edges.iter().any(|e| edges.contains(&e.id())) {
                    edges.extend(x.edges.iter().map(|e| e.id()));
                    piece.push(x);
                } else {
                    apart.push(x);
                }
            }
            left = apart;
            if piece.len() == before {
                return Ok(piece);
            }
        }
    }

    /// Whether `piece` is no wider across the axis than `two`, straight from one of its places to another.
    fn neck(
        round: &Round,
        piece: &[&Window<'_>],
        two: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let mut at: Vec<Vec3> = Vec::new();
        for e in piece.iter().flat_map(|w| &w.edges) {
            pay(budget, stop, 1)?;
            for v in [e.start(), e.end()] {
                let off = v.point() - round.at;
                at.push(off - round.axis * off.dot(round.axis));
            }
        }
        pay(budget, stop, at.len().saturating_mul(at.len()))?;
        let mut most = Vec3::new(0.0, 0.0, 0.0);
        for (i, &p) in at.iter().enumerate() {
            for &q in at.iter().skip(i + 1) {
                if (q - p).length() > most.length() {
                    most = q - p;
                }
            }
        }
        let Some(u) = most.normalized() else {
            return Ok(true);
        };
        let edges = piece.iter().flat_map(|w| w.edges.iter().copied());
        Ok(ends(edges, u.as_vec(), budget, stop)?.is_some_and(|s| s.wide() <= two + s.off))
    }

    /// Whether the moved side meets the moved `plane` all along `window`, and whether its two ends agree on that.
    /// `None` where the window is not read.
    fn meets(
        &self,
        round: &Round,
        plane: (Point3, Vec3),
        window: &Window<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(bool, bool)>, OffsetError> {
        // The gap between the moved ends is as long as the window and at most the wall more either way.
        let edges = window.edges.iter().copied();
        let Some(run) = ends(edges, round.axis, budget, stop)? else {
            return Ok(None);
        };
        let [low, high] = run.about(round.at);
        let [a, b] = [low - self.wall, high + self.wall].map(|s| round.inside(plane, s)[1]);
        let need = round.need(self.wall);
        let zone = self.rest.resolution().zone().mm();
        let one_way = (a > need) == (b > need) || (a - b).abs() < zone;
        Ok(Some((a.min(b) > need, one_way)))
    }

    /// Of the planes `on` that `round` meets, the one most across its axis, if there is one and the boss
    /// passes through it whole. Where two are equally so neither is, whichever comes first. Before the boss is by itself its ends are not
    /// known, and that is not asked.
    fn most_across(
        &self,
        round: &Round,
        on: &BTreeSet<FaceId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, OffsetError> {
        let mut most: Option<(f64, FaceId, (Point3, Vec3))> = None;
        let mut next = f64::NEG_INFINITY;
        for &a in on {
            pay(budget, stop, 1)?;
            if let Some(plane) = self.rest.face(a).and_then(outward_plane) {
                let along = plane.1.dot(round.axis).abs();
                match most {
                    Some(m) if along <= m.0 => next = next.max(along),
                    _ => {
                        next = most.map_or(next, |m| m.0);
                        most = Some((along, a, plane));
                    }
                }
            }
        }
        let Some((along, a, plane)) = most else {
            return Ok(None);
        };
        if along - next <= EFF_ZERO_RAD {
            return Ok(None);
        }
        if self.hollow_of.is_none() {
            return Ok(Some(a));
        }
        let Some(run) = extent(self.own, round.axis, budget, stop)? else {
            return Ok(None);
        };
        let [low, high] = run.about(round.at).map(|s| round.inside(plane, s));
        let zone = self.rest.resolution().zone().mm();
        let passes = |a: [f64; 2], b: [f64; 2]| a[1] <= zone && b[0] >= -zone;
        Ok((passes(low, high) || passes(high, low)).then_some(a))
    }

    /// Whether no hollow runs through `window` beside `round`, or the moved faces say how it does: it is no
    /// wider than twice the wall, along the axis or across it, or the moved side meets the moved face
    /// all along it. Where it goes round a corner of the body, its `piece` is asked as a whole: how wide it is
    /// straight across, and whether the moved side meets every moved face of it.
    fn told(
        &self,
        round: &Round,
        window: &Window<'_>,
        piece: &[&Window<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let two = 2.0 * self.wall;
        let edges = || window.edges.iter().copied();
        // No wider but for the rounding of its own ends.
        let shut = |s: Option<Span>| s.is_some_and(|s| s.wide() <= two + s.off);
        let Some(plane) = self.rest.face(window.on).and_then(outward_plane) else {
            // A curved face is asked for its length along the axis alone.
            return Ok(shut(ends(edges(), round.axis, budget, stop)?));
        };
        // Where the boss stands over a corner of a pocket the way in is all its windows together.
        let mut single = true;
        if let Some(hollow_of) = self.hollow_of {
            let hollow = hollow_of.get(&window.on);
            for (_, b) in &self.boss.foot {
                pay(budget, stop, 1)?;
                single &= *b == window.on || hollow_of.get(b) != hollow;
            }
        }
        let n = plane.1;
        let alone = piece.len() < 2;
        if single && !alone && Self::neck(round, piece, two, budget, stop)? {
            return Ok(true);
        }
        if single
            && alone
            && let Some(across) = n.cross(round.axis).normalized()
            && shut(ends(edges(), across.as_vec(), budget, stop)?)
        {
            return Ok(true);
        }
        let flat = round.axis - n * n.dot(round.axis);
        let short = match flat.normalized() {
            Some(way) => shut(ends(edges(), way.as_vec(), budget, stop)?),
            None => false,
        };
        // Meeting for a part of the way only is told by neither.
        let Some((mut meets, one_way)) = self.meets(round, plane, window, budget, stop)? else {
            return Ok(false);
        };
        for other in piece.iter().filter(|x| x.on != window.on) {
            pay(budget, stop, 1)?;
            let plane = self.rest.face(other.on).and_then(outward_plane);
            let Some(plane) = plane.filter(|_| meets) else {
                meets = false;
                break;
            };
            let met = self.meets(round, plane, other, budget, stop)?;
            meets = met.is_some_and(|(all, _)| all);
        }
        Ok(single && meets || short && one_way)
    }
}

/// How far `part` reaches past the plane face `a` of `rest`; `None` where that is not told.
fn past(
    part: &Brep,
    rest: &Brep,
    a: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, OffsetError> {
    let Some((o, n)) = rest.face(a).and_then(outward_plane) else {
        return Ok(None);
    };
    let reach = extent(part, n, budget, stop)?;
    Ok(reach.map(|s| (s.high - n.dot(o - s.from) + s.off).max(0.0)))
}

/// The least and the greatest of `u . (x - from)` over some points.
#[derive(Clone, Copy)]
struct Span {
    /// One of the points: differences are projected, so that places far from the origin keep theirs.
    from: Point3,
    u: Vec3,
    low: f64,
    high: f64,
    /// More than the width can be off by the rounding of the points' coordinates.
    off: f64,
}

/// What the coordinates of a point on an edge may be off by, for each unit of the largest: a few places
/// ([`scx_curve::Curve::ends_along`]), at both ends, and the projection's own, eight times over.
const PLACES: f64 = 64.0 * f64::EPSILON;

fn largest(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

impl Span {
    const fn wide(&self) -> f64 {
        self.high - self.low
    }

    /// An upper bound on the width.
    const fn most(&self) -> f64 {
        self.high - self.low + self.off
    }

    /// The ends as heights over `at`.
    fn about(&self, at: Point3) -> [f64; 2] {
        let from = self.u.dot(self.from - at);
        [from + self.low, from + self.high]
    }

    /// How far the points lie inside the plane through `o` whose outward normal is the direction, and what
    /// that may be off by.
    fn inside(&self, o: Point3) -> (f64, f64) {
        let inside = self.u.dot(o - self.from) - self.low;
        (inside, self.off.max(PLACES * largest(o)))
    }
}

/// The [`Span`] of `part`, whose faces are all ruled, so that its edges have both ends; `None` for another face,
/// or an edge not read. Every id of a face or an edge takes a unit.
fn extent(
    part: &Brep,
    u: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Span>, OffsetError> {
    for f in ids(part.face_slots()).map(FaceId::from_raw) {
        pay(budget, stop, 1)?;
        let ruled = part.face(f).is_none_or(|f| {
            matches!(
                f.surface(),
                Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
            )
        });
        if !ruled {
            return Ok(None);
        }
    }
    let mut span = None;
    for e in ids(part.edge_slots()).map(EdgeId::from_raw) {
        pay(budget, stop, 1)?;
        if let Some(e) = part.edge(e)
            && !reach(&mut span, e, u, budget, stop)?
        {
            return Ok(None);
        }
    }
    Ok(span)
}

/// The [`Span`] of `edges`; `None` where one is not read, or there is none. Every edge takes a unit.
fn ends<'a>(
    edges: impl Iterator<Item = Edge<'a>>,
    u: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Span>, OffsetError> {
    let mut span = None;
    for e in edges {
        pay(budget, stop, 1)?;
        if !reach(&mut span, e, u, budget, stop)? {
            return Ok(None);
        }
    }
    Ok(span)
}

/// `span` with the ends of `e` along `u`; whether they are read.
fn reach(
    span: &mut Option<Span>,
    e: Edge<'_>,
    u: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let ends = match e.shape() {
        EdgeShape::Collapsed => Some([e.start().point(); 2]),
        EdgeShape::Curve { curve, interval } => {
            match curve.ends_along_within(interval.min(), interval.max(), u, budget, stop) {
                Ok(ends) => ends,
                Err(e) => match OffsetError::of_spent(e.kind()) {
                    Some(spent) => return Err(spent),
                    None => None,
                },
            }
        }
    };
    let Some(ends) = ends else { return Ok(false) };
    for p in ends {
        let s = span.get_or_insert(Span {
            from: p,
            u,
            low: 0.0,
            high: 0.0,
            off: PLACES * largest(p),
        });
        let at = u.dot(p - s.from);
        (s.low, s.high) = (s.low.min(at), s.high.max(at));
        s.off = s.off.max(PLACES * largest(p));
    }
    Ok(true)
}

/// The most directions [`Part::narrow`] reads.
const MAX_WAYS: usize = 16;

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use scx_boolean::boolean;
    use scx_brep::op::{NoTrace, Proofs, Scratch, Settings};
    use scx_brep::{Document, EntityKind};
    use scx_num::frame::Frame;

    use super::*;
    use crate::terms::payments::stopped_after;

    fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    fn boxed(low: [f64; 3], size: [f64; 3]) -> Brep {
        let at = Frame::new(Point3::new(low[0], low[1], low[2]), Vec3::Z, Vec3::X).unwrap();
        with(|cx| {
            scx_make::block(&at, size.map(Length::from_mm), cx)
                .unwrap()
                .body
        })
    }

    /// A block 40 x 40 x 20 with a pin of radius 2.5 over its edge y = 40, half a unit into it, from z = 19
    /// up to 23, and `spare` ids of faces and of edges that nothing holds.
    fn body(spare: u32) -> Brep {
        let at = Frame::new(Point3::new(20.0, 42.0, 19.0), Vec3::Z, Vec3::X).unwrap();
        let (r, h) = (Length::from_mm(2.5), Length::from_mm(4.0));
        let block = boxed([0.0; 3], [40.0, 40.0, 20.0]);
        let whole = with(|cx| {
            let pin = scx_make::cylinder(&at, r, h, cx).unwrap().body;
            boolean(&block, &pin, BooleanOp::Union, cx).unwrap().body
        });
        let mut draft = whole.edit();
        draft.skip(EntityKind::Face, spare).unwrap();
        draft.skip(EntityKind::Edge, spare).unwrap();
        draft.finish(&Document::default()).unwrap().0
    }

    type Walk = fn(&Brep, &mut Budget, &Stop) -> Result<(), OffsetError>;

    /// Every walk over a body here pays for an id before it looks it up, a deleted one's too: what it spends
    /// grows by the spare ids, a grant that ends among them is spent, and a stop there is heard.
    #[test]
    fn a_walk_pays_for_deleted_ids_and_hears_a_stop_among_them() {
        let walks: [(&str, Walk, u64); 5] = [
            ("bosses", |b, m, s| bosses(b, m, s).map(drop), 2),
            ("hollows", |b, m, s| hollows(b, m, s).map(drop), 2),
            ("extent", |b, m, s| extent(b, Vec3::Z, m, s).map(drop), 2),
            ("size", |b, m, s| size(b, m, s).map(drop), 1),
            (
                "narrow",
                |b, m, s| {
                    let part = Part {
                        opened: &BTreeSet::new(),
                        wall: 0.1,
                        body: b,
                        hollow_of: BTreeMap::new(),
                    };
                    part.narrow(b, m, s).map(drop)
                },
                // the faces once, and faces and edges for each of the box's three ways and the pin's
                1,
            ),
        ];
        let (none, many) = (body(0), body(20_000));
        for (name, walk, tables) in walks {
            let spent = |b: &Brep| {
                let mut budget = Budget::unlimited();
                walk(b, &mut budget, &Stop::new()).unwrap();
                budget.used()
            };
            let (few, all) = (spent(&none), spent(&many));
            assert!(all >= few + tables * 20_000, "{name}: {few}, {all}");
            for limit in [few + 1, few + 10_000, all - 1] {
                let got = walk(&many, &mut Budget::new(limit), &Stop::new());
                assert!(
                    matches!(got, Err(OffsetError::Exhausted)),
                    "{name}: {got:?}"
                );
            }
            // from the start, among the spare ids of the faces, and near the end
            for after in [0, few + 10_000, all - 20_000] {
                let mut budget = Budget::unlimited();
                let got = stopped_after(after, |stop| walk(&many, &mut budget, stop));
                assert!(matches!(got, Err(OffsetError::Stopped)), "{name}: {got:?}");
                assert!(budget.used() < all, "{name}");
            }
        }
    }

    /// 1.2 along x and 1.6 along y are 2 along (0.6, 0.8). At 6 000 000 the coordinates hold 2 and
    /// 5.6e-10 more; projecting each point by itself gives 2.0 there. Read from one of the points, and with
    /// what the coordinates may be off by, the width is never told as less than it is.
    #[test]
    fn a_width_far_from_the_origin_is_not_rounded_down() {
        let far = 6_000_000.0;
        let slab = boxed([far, far, 0.0], [1.2, 1.600_000_001, 5.0]);
        let u = Vec3::new(0.6, 0.8, 0.0);
        let mut budget = Budget::unlimited();
        let span = extent(&slab, u, &mut budget, &Stop::new())
            .unwrap()
            .unwrap();
        assert!(span.most() > 2.000_000_000_5, "{}", span.most());
        assert!(span.most() < 2.000_001, "{}", span.most());
    }

    /// What is left between two walls counts as nothing under the resolution only, and is recorded where it is
    /// more than rounding.
    #[test]
    fn a_hollow_is_left_out_only_where_it_is_thinner_than_the_resolution() {
        let opened = BTreeSet::new();
        // 2 wide with a wall under 1: `left` stays between the walls
        for (left, made, said) in [
            (0.0, false, false),
            (-0.5, false, false),
            (1e-9, false, true),
            (9.9e-6, false, true),
            (1.000_001e-5, true, false),
            (1e-3, true, false),
        ] {
            let slab = boxed([0.0; 3], [2.0, 30.0, 40.0]);
            let part = Part {
                opened: &opened,
                wall: (2.0 - left) / 2.0,
                body: &slab,
                hollow_of: BTreeMap::new(),
            };
            let got = part
                .narrow(&slab, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            assert_eq!(matches!(got, Left::Room), made, "{left}");
            let film = match got {
                Left::Film(film) => Some(film),
                _ => None,
            };
            assert_eq!(film.is_some(), said, "{left}: {film:?}");
            if let Some(film) = film {
                assert_eq!(film.how, Removal::Closed);
                // 30 x 40, no more than its box
                assert!(film.area >= 1200.0 && film.area < 1201.0, "{film:?}");
                assert!(film.bound >= film.area * left, "{film:?}");
            }
        }
    }
}
