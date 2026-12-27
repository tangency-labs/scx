// Written for solidcorex. Apache-2.0.
//! Closed shells a face passes whole when it moves (row PF7269).
//!
//! A local edit moves a face and carries the faces beside it. A hollow in the material shares
//! no edge with either, so a hole's wall that grows over it leaves its shell standing in the
//! hole's air: a void inside a void, whose volume is taken off a second time. No face crosses
//! another there, so neither a crossing search nor the full check sees it. The same goes for a
//! separate lump that a raised face takes in.
//!
//! The space the faces passed is all air, or all material, so such a shell bounds nothing any
//! more, and it is removed with everything inside it ([`without_engulfed`]).
//!
//! **Which.** The faces joined by edges and vertices are one set, and a set each of whose faces
//! parts two regions is closed. The regions say which set lies in which. A closed set the edit
//! left as it was, with nothing in it that changed, is a candidate; every other set stays where
//! it is, so whatever holds the edit (the skin round a cavity whose wall moved) is never asked.
//!
//! **What is right.** The edit is made on the body without the candidates near it, and they are
//! put back by a Boolean: the lumps loose in its air added, the hollows in its material cut
//! out, a hollow as the air in it only. The space a face takes away was material of the body
//! without them, and the space it adds was air. So:
//! - space taken away can reach a hollow, and a lump in that hollow, which it cuts: the lump is
//!   not put back, it is what cutting the hollow's air out leaves of the material round it;
//! - space added can reach a loose lump, and a hollow in that lump, which it fills;
//! - a lump loose in air is in no space taken away, a hollow in material in none added.
//!
//! The Boolean reads the whole of each shell, so no point of it stands for the rest, and a
//! contact at an edge, at a vertex or along a face is settled where it lies.
//!
//! - Nothing of a set is left: it was passed whole, up to a contact, and is removed.
//! - All of every set is left, in one piece: the edit stands as it was.
//! - Part of one is left: the Boolean's body is the answer. A set is put back with all that
//!   holds it and lies in it. Where every set of such a group is whole, the group is left in
//!   place and keeps its ids; a group with a set that is cut or gone is made anew, also what in
//!   it is not cut (a lump in the clear in a hollow that is), and the changes say what each
//!   entity became. Where the Boolean removed a feature under the resolution, every group near
//!   is made anew.
//! - The Boolean has no answer: its refusal is the edit's.
//!
//! Not asked: a changed shell that leaves the hollow it lies in whole, through the material
//! round it.
//!
//! perf: a body of one closed shell stops there, whatever holes it has; one with no candidate
//! near reads its shells and their boxes. One with a candidate whose box the moved faces come
//! near pays the body without the candidates and one Boolean for the lumps, one for the
//! hollows, twice where one shell is cut and another not.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanError, BooleanOp, NoItems};
use scx_brep::op::{Cx, Done, Report, WarningKind, marked, note_owed};
use scx_brep::{Brep, Changes, Entity, FaceId, Origin, RegionId, ShellId};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::extent3d::Extent3d;
use scx_surface::Surface;

use crate::error::{LocalDefect, LocalError};
use crate::wedge::operand_as;

/// Faces joined by edges and vertices, and where they lie among the others.
struct Set {
    faces: BTreeSet<FaceId>,
    /// Whether each of its faces parts two regions.
    closed: bool,
    /// The set round the region this one lies in, by the regions' own shells.
    within: Option<usize>,
    /// The region round it, where one leads to it from the outside.
    round: Option<RegionId>,
}

/// The sets of faces of `body`, each with the one it lies in.
fn sets(body: &Brep) -> Vec<Set> {
    // Faces at one vertex are one set; a face with no vertex stands alone.
    let mut at: BTreeMap<_, Vec<FaceId>> = BTreeMap::new();
    let ends = |f: scx_brep::Face<'_>| {
        f.uses()
            .flat_map(|u| [u.edge().start().id(), u.edge().end().id()])
            .collect::<BTreeSet<_>>()
    };
    for f in body.faces() {
        for v in ends(f) {
            at.entry(v).or_default().push(f.id());
        }
    }
    let regions: BTreeMap<ShellId, RegionId> =
        body.shells().map(|s| (s.id(), s.record().region)).collect();
    let mut seen = BTreeSet::new();
    let mut out: Vec<Set> = Vec::new();
    // The regions each set bounds, and the sets that bound each region.
    let mut bounds: Vec<BTreeSet<RegionId>> = Vec::new();
    let mut round: BTreeMap<RegionId, BTreeSet<usize>> = BTreeMap::new();
    for f in body.faces() {
        if !seen.insert(f.id()) {
            continue;
        }
        let mut faces = BTreeSet::from([f.id()]);
        let mut next = vec![f];
        let mut closed = true;
        let mut own = BTreeSet::new();
        while let Some(f) = next.pop() {
            let sides = f.record().sides.map(|s| regions.get(&s).copied());
            closed &= matches!(sides, [Some(a), Some(b)] if a != b);
            own.extend(sides.into_iter().flatten());
            for v in ends(f) {
                for &g in at.get(&v).into_iter().flatten() {
                    if faces.insert(g) {
                        seen.insert(g);
                        next.extend(body.face(g));
                    }
                }
            }
        }
        for &r in &own {
            round.entry(r).or_default().insert(out.len());
        }
        bounds.push(own);
        out.push(Set {
            faces,
            closed,
            within: None,
            round: None,
        });
    }
    // From the outside in: a set met from one region holds the others it bounds.
    let mut met = BTreeSet::new();
    let mut read = BTreeSet::from([RegionId::OUTSIDE]);
    let mut next = vec![(RegionId::OUTSIDE, None)];
    while let Some((region, holder)) = next.pop() {
        for &k in round.get(&region).into_iter().flatten() {
            if !met.insert(k) {
                continue;
            }
            if let Some(set) = out.get_mut(k) {
                set.within = holder;
                set.round = Some(region);
            }
            for &r in bounds.get(k).into_iter().flatten() {
                if read.insert(r) {
                    next.push((r, Some(k)));
                }
            }
        }
    }
    // One no region leads to is not placed, and is no candidate.
    for (k, set) in out.iter_mut().enumerate() {
        set.closed &= met.contains(&k);
    }
    out
}

/// The sets that hold set `k`, the nearest first.
fn holders(sets: &[Set], k: usize) -> impl Iterator<Item = usize> + '_ {
    core::iter::successors(sets.get(k).and_then(|s| s.within), |&k| {
        sets.get(k).and_then(|s| s.within)
    })
}

/// The closed sets all of whose faces `still` says are as they were, with every set in them.
fn candidates(sets: &[Set], still: impl Fn(FaceId) -> bool) -> BTreeSet<usize> {
    let mut held = BTreeSet::new();
    for (k, set) in sets.iter().enumerate() {
        if !set.closed || !set.faces.iter().all(|&f| still(f)) {
            // what holds a set already held is held
            for h in core::iter::once(k).chain(holders(sets, k)) {
                if !held.insert(h) {
                    break;
                }
            }
        }
    }
    (0..sets.len()).filter(|k| !held.contains(k)).collect()
}

/// The faces of the closed shells of `body` that no face of `moved` is on or in: a move of those
/// leaves them as they are, and what it passes of them is [`without_engulfed`]'s.
pub(crate) fn loose(body: &Brep, moved: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    // One closed shell, both of its sides.
    if body.shells().len() <= 2 {
        return BTreeSet::new();
    }
    let sets = sets(body);
    faces_of(&sets, &candidates(&sets, |f| !moved.contains(&f)))
}

/// The lumps of `body` loose in the air outside it that no face of `moved` is on or in, with all
/// that lies in them, whose boxes come within `zone` of one of `rooms`: a body of their own, or
/// `None` where there are none.
///
/// perf: reads the shells of a body with more than one closed shell, and copies those lumps.
pub(crate) fn loose_lumps(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    rooms: &[Extent3d],
    zone: f64,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, LocalError> {
    if body.shells().len() <= 2 {
        return Ok(None);
    }
    let sets = sets(body);
    let still = candidates(&sets, |f| !moved.contains(&f));
    let near = |f: &FaceId| {
        body.face(*f)
            .and_then(scx_brep::Face::bounding_box)
            .is_none_or(|b| rooms.iter().any(|r| !b.are_disjoint(r, zone)))
    };
    let first: BTreeSet<usize> = still
        .iter()
        .copied()
        .filter(|&k| {
            sets.get(k).is_some_and(|s| {
                s.within.is_none() && in_solid(body, s) == Some(false) && s.faces.iter().any(near)
            })
        })
        .collect();
    if first.is_empty() {
        return Ok(None);
    }
    let round = first
        .iter()
        .filter_map(|&k| sets.get(k).and_then(|s| s.round))
        .collect();
    let with = still
        .iter()
        .copied()
        .filter(|&k| first.contains(&k) || holders(&sets, k).any(|h| first.contains(&h)))
        .collect();
    alone(body, &faces_of(&sets, &with), &round, false, cx).map(Some)
}

/// The faces of the sets `of`.
fn faces_of(sets: &[Set], of: &BTreeSet<usize>) -> BTreeSet<FaceId> {
    of.iter()
        .filter_map(|&k| sets.get(k))
        .flat_map(|s| s.faces.iter().copied())
        .collect()
}

/// `body` without the closed sets of faces `gone`: their shells, edges and vertices, and every
/// region left with no shell.
fn without(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<(Brep, Changes), LocalError> {
    let mut draft = body.edit();
    let (mut shells, mut kept) = (BTreeSet::<ShellId>::new(), BTreeSet::<ShellId>::new());
    let (mut edges, mut vertices) = (BTreeSet::new(), BTreeSet::new());
    for f in body.faces() {
        let sides = f.record().sides;
        if !gone.contains(&f.id()) {
            kept.extend(sides);
            continue;
        }
        shells.extend(sides);
        for u in f.uses() {
            edges.insert(u.edge().id());
            vertices.extend(u.edge().geometry().ends);
        }
        draft.remove_face(f.id());
    }
    for e in edges {
        draft.remove_edge(e);
    }
    for v in vertices {
        draft.remove_vertex(v);
    }
    shells.retain(|s| !kept.contains(s));
    let mut held: BTreeSet<RegionId> = BTreeSet::new();
    for s in body.shells() {
        if shells.contains(&s.id()) {
            draft.remove_shell(s.id());
        } else {
            held.insert(s.record().region);
        }
    }
    for r in body.regions() {
        if !r.is_outside() && !held.contains(&r.id()) {
            draft.remove_region(r.id());
        }
    }
    draft
        .finish(cx.doc)
        .map_err(|un| LocalDefect::Finish(un.cause).into())
}

/// The sets of faces `of`, each with all that lies in it, as a body of their own with the
/// regions `round` them outside; `hollow`: material and air changed over.
fn alone(
    body: &Brep,
    of: &BTreeSet<FaceId>,
    round: &BTreeSet<RegionId>,
    hollow: bool,
    cx: &Cx<'_>,
) -> Result<Brep, LocalError> {
    let mut draft = body.edit();
    let mut shells = BTreeSet::<ShellId>::new();
    let (mut edges, mut vertices) = (BTreeSet::new(), BTreeSet::new());
    for f in body.faces() {
        if !of.contains(&f.id()) {
            draft.remove_face(f.id());
            continue;
        }
        shells.extend(f.record().sides);
        for u in f.uses() {
            edges.insert(u.edge().id());
            vertices.extend(u.edge().geometry().ends);
        }
    }
    for e in body.edges().filter(|e| !edges.contains(&e.id())) {
        draft.remove_edge(e.id());
    }
    for v in body.vertices().filter(|v| !vertices.contains(&v.id())) {
        draft.remove_vertex(v.id());
    }
    let mut held: BTreeSet<RegionId> = BTreeSet::new();
    for s in body.shells() {
        let region = s.record().region;
        if !shells.contains(&s.id()) {
            draft.remove_shell(s.id());
        } else if !round.contains(&region) {
            held.insert(region);
        } else if let Some(s) = draft.shell_mut(s.id()) {
            s.region = RegionId::OUTSIDE;
        }
    }
    for r in body.regions().filter(|r| !r.is_outside()) {
        if !held.contains(&r.id()) {
            draft.remove_region(r.id());
        } else if hollow && let Some(r) = draft.region_mut(r.id()) {
            r.solid = !r.solid;
        }
    }
    draft
        .finish(cx.doc)
        .map(|(b, _)| b)
        .map_err(|un| LocalDefect::Finish(un.cause).into())
}

/// Whether the region round set `s` of `body` is material; `None` where none leads to it.
fn in_solid(body: &Brep, s: &Set) -> Option<bool> {
    body.region(s.round?).map(scx_brep::Region::is_solid)
}

/// `less` with the sets `asked` of `made` put back: the lumps added, then the hollows cut out,
/// their entities named as `made`'s own. Each Boolean has what `budget` has left, and its work is
/// charged there.
///
/// # Errors
///
/// The stop, and the Boolean's refusal.
fn put_back(
    made: &Brep,
    less: &Brep,
    sets: &[Set],
    asked: &BTreeSet<usize>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, LocalError> {
    let mut out: Option<Done<NoItems>> = None;
    for (hollow, op) in [(false, BooleanOp::Union), (true, BooleanOp::Subtract)] {
        // The outermost of the sets asked that lie in air, or in material.
        let first: BTreeSet<usize> = asked
            .iter()
            .copied()
            .filter(|&k| !holders(sets, k).any(|h| asked.contains(&h)))
            .filter(|&k| sets.get(k).and_then(|s| in_solid(made, s)) == Some(hollow))
            .collect();
        if first.is_empty() {
            continue;
        }
        let round = first
            .iter()
            .filter_map(|&k| sets.get(k).and_then(|s| s.round))
            .collect();
        let with: BTreeSet<usize> = asked
            .iter()
            .copied()
            .filter(|&k| first.contains(&k) || holders(sets, k).any(|h| first.contains(&h)))
            .collect();
        let tool = alone(made, &faces_of(sets, &with), &round, hollow, cx)?;
        let to = out.as_ref().map_or(less, |d| &d.body);
        let mut own = Budget::new(budget.remaining());
        let step = cx.metered(&mut own, |cx| scx_boolean::boolean(to, &tool, op, cx));
        let mut step = match step {
            Ok(step) => step,
            Err(BooleanError::Cancelled) => return Err(LocalError::Stopped),
            Err(BooleanError::Exhausted { .. }) => {
                let limit = budget.limit();
                return Err(LocalError::Boolean(BooleanError::Exhausted { limit }));
            }
            Err(e) => return Err(LocalError::Boolean(e)),
        };
        budget.record(step.report.work);
        operand_as(&mut step.changes, |_, x| match x {
            Entity::Face(f) => vec![Origin::Face(f)],
            Entity::Edge(e) => vec![Origin::Edge(e)],
            Entity::Vertex(v) => vec![Origin::Vertex(v)],
            Entity::Region(_) | Entity::Shell(_) => Vec::new(),
        });
        out = Some(match out {
            Some(d) => d.then(step),
            None => step,
        });
    }
    Ok(out.unwrap_or_else(|| Done::new(less.clone(), Changes::default(), Report::empty(0))))
}

/// What a Boolean left of a set.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Left {
    Nothing,
    /// Each face, edge and vertex as it was.
    Whole,
    Part,
}

/// What `back` left of each of the sets `asked` of `made`.
fn left(
    made: &Brep,
    less: &Brep,
    sets: &[Set],
    asked: &BTreeSet<usize>,
    back: &Done<NoItems>,
) -> BTreeMap<usize, Left> {
    // How often each entity of the sets is there again, and whether anything else is new.
    let mut again: BTreeMap<Entity, usize> = BTreeMap::new();
    let mut other = false;
    let c = &back.changes;
    let mut take = |e: Entity, from: &[Origin]| {
        let own: Vec<Entity> = from.iter().filter_map(|o| o.part_of()).collect();
        for &o in &own {
            *again.entry(o).or_default() += 1;
        }
        other |= !matches!(own[..], [o] if from.len() == 1 && o.kind() == e.kind());
    };
    for (f, from) in &c.faces.created {
        take(Entity::Face(*f), from.as_slice());
    }
    for (e, from) in &c.edges.created {
        take(Entity::Edge(*e), from.as_slice());
    }
    for (v, from) in &c.vertices.created {
        take(Entity::Vertex(*v), from.as_slice());
    }
    let mut out = BTreeMap::new();
    let mut count = [
        less.faces().len(),
        less.edges().len(),
        less.vertices().len(),
    ];
    for &k in asked {
        let Some(set) = sets.get(k) else { continue };
        let (mut edges, mut vertices) = (BTreeSet::new(), BTreeSet::new());
        for f in set.faces.iter().filter_map(|&f| made.face(f)) {
            for u in f.uses() {
                edges.insert(u.edge().id());
                vertices.extend(u.edge().geometry().ends);
            }
        }
        let was = [set.faces.len(), edges.len(), vertices.len()];
        let all = (set.faces.iter().map(|&f| Entity::Face(f)))
            .chain(edges.into_iter().map(Entity::Edge))
            .chain(vertices.into_iter().map(Entity::Vertex));
        let times: Vec<usize> = all.map(|e| again.get(&e).copied().unwrap_or(0)).collect();
        let is = if times.iter().all(|&n| n == 0) {
            Left::Nothing
        } else if times.iter().all(|&n| n == 1) {
            count = [count[0] + was[0], count[1] + was[1], count[2] + was[2]];
            Left::Whole
        } else {
            Left::Part
        };
        out.insert(k, is);
    }
    // A cut only shows as something new, or as other counts. A feature removed under the
    // resolution is on the Boolean's own record. Neither names the set, so none is whole.
    let now = [&back.body].map(|b| [b.faces().len(), b.edges().len(), b.vertices().len()]);
    let told = back.report.warnings.iter().any(|w| {
        !matches!(
            w.kind,
            WarningKind::Sampled { .. } | WarningKind::Decided { .. }
        )
    });
    let part = out.values().any(|&l| l == Left::Part);
    if told || (!part && (other || now != [count])) {
        for l in out.values_mut() {
            *l = Left::Part;
        }
    }
    out
}

/// `done`, a local edit of `body`, without what its faces passed of the closed shells (module
/// docs). An open sheet near the faces that moved is not read, and the question is owed on the
/// body ([`Owed::EditPairs`]). The edit and the question are one operation: the Booleans have what
/// the edit's own work (`done`'s report) left of the budget.
///
/// # Errors
///
/// [`LocalError::Stopped`] when the stop flag was set, the defects of the body read, and
/// [`LocalError::Boolean`] with the refusal of the Boolean that puts a shell back, or that the
/// budget ran out in it. The work done is then noted in the scratch, as no report carries it.
pub fn without_engulfed<K>(
    body: &Brep,
    done: Done<K>,
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    let edit = done.report.work;
    let mut budget = Budget::new(cx.settings.budget);
    budget.record(edit);
    without_engulfed_on(body, done, &mut budget, cx)
        .inspect_err(|_| cx.scratch.note_unreported(edit))
}

/// [`without_engulfed`] on the caller's `budget`, which holds what the edit's own work left of it
/// and is charged the question's.
///
/// # Errors
///
/// [`without_engulfed`]'s; the question's own work is then noted in the scratch.
pub fn without_engulfed_on<K>(
    body: &Brep,
    done: Done<K>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    // One closed shell, both of its sides: nothing it could pass whole.
    if done.body.shells().len() <= 2 {
        return Ok(done);
    }
    let before = budget.used();
    asked_in(body, done, budget, cx).inspect_err(|_| {
        let spent = budget.used().saturating_sub(before);
        cx.scratch.note_unreported(spent);
    })
}

/// [`without_engulfed_on`] of a body with more than one closed shell.
fn asked_in<K>(
    body: &Brep,
    done: Done<K>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    let made = &done.body;
    let stopped = |cx: &Cx<'_>| cx.stop.check().map_err(|_| LocalError::Stopped);
    stopped(cx)?;
    let changed: BTreeSet<FaceId> = scx_check::faces_since(made, body).into_iter().collect();
    if changed.is_empty() {
        return Ok(done);
    }
    let (before, after) = (sets(body), sets(made));
    // Candidates in both bodies: what holds a changed face in either stays in both.
    let mut every = faces_of(&after, &candidates(&after, |f| !changed.contains(&f)));
    let asked = loop {
        stopped(cx)?;
        let was = faces_of(&before, &candidates(&before, |f| every.contains(&f)));
        let is = candidates(&after, |f| was.contains(&f));
        let next = faces_of(&after, &is);
        if next == every {
            break is;
        }
        every = next;
    };
    // Where the faces moved lies in the boxes of what changed, as it was and as it is; nowhere
    // is left out where one of them has none. A flat face that stays on its plane and is only
    // trimmed anew does not count: what it gained or lost lies between the edges of the faces
    // that did move, so in their box. (A plate's top is trimmed by every hole in it.)
    let trimmed = |f: FaceId| {
        matches!((body.face(f), made.face(f)), (Some(a), Some(b))
            if matches!(a.surface(), Surface::Plane(_)) && a.surface() == b.surface())
    };
    let way = [body, made]
        .into_iter()
        .flat_map(|b| {
            b.faces()
                .filter(|f| changed.contains(&f.id()) || made.face(f.id()).is_none())
                .filter(|f| !trimmed(f.id()))
        })
        .map(scx_brep::Face::bounding_box)
        .collect::<Option<Vec<_>>>()
        .and_then(|b| b.into_iter().reduce(Extent3d::union));
    let zone = cx.doc.resolution().zone().mm();
    // A candidate is near with everything in it, and with all that holds it.
    let outermost = |k: usize| {
        holders(&after, k)
            .filter(|h| asked.contains(h))
            .last()
            .unwrap_or(k)
    };
    let meets = |s: &Set| {
        way.is_none_or(|w| {
            s.faces.iter().any(|&f| {
                made.face(f)
                    .and_then(scx_brep::Face::bounding_box)
                    .is_none_or(|b| !b.are_disjoint(&w, zone))
            })
        })
    };
    // An open sheet bounds nothing a ray could tell: it stays with what holds it, owed.
    let open = after
        .iter()
        .any(|s| !s.closed && s.faces.is_disjoint(&changed) && meets(s));
    let near: BTreeSet<usize> = asked
        .iter()
        .filter(|&&k| after.get(k).is_some_and(meets))
        .map(|&k| outermost(k))
        .collect();
    let asked: BTreeSet<usize> = asked
        .iter()
        .copied()
        .filter(|&k| near.contains(&outermost(k)))
        .collect();
    if asked.is_empty() {
        return Ok(if open { owed(done, cx) } else { done });
    }
    let every = faces_of(&after, &asked);
    let (mut less, mut cut) = without(made, &every, cx)?;
    let mut asked = asked;
    let edit = budget.used();
    let done = loop {
        stopped(cx)?;
        let back = put_back(made, &less, &after, &asked, budget, cx)?;
        let work = budget.used().saturating_sub(edit);
        let left = left(made, &less, &after, &asked, &back);
        let of = |l: Left| -> BTreeSet<usize> {
            (left.iter().filter(|x| *x.1 == l).map(|x| *x.0)).collect()
        };
        if of(Left::Part).is_empty() {
            // The edit's own body, ids and all, less what is gone.
            let gone = of(Left::Nothing);
            let mut done = if gone.is_empty() {
                let mut done = done;
                done.report.work += work;
                done
            } else {
                let (less, changes) = without(made, &faces_of(&after, &gone), cx)?;
                done.then(Done::new(less, changes, Report::empty(work)))
            };
            done.note_all(&back.body);
            break done;
        }
        // A group that is whole stays in place with its ids: only the others are put back.
        let cutting: BTreeSet<usize> = asked
            .iter()
            .copied()
            .filter(|k| left.get(k) != Some(&Left::Whole))
            .map(&outermost)
            .collect();
        let rest: BTreeSet<usize> = asked
            .iter()
            .copied()
            .filter(|&k| cutting.contains(&outermost(k)))
            .collect();
        if rest.len() == asked.len() {
            let changes = cut.then(back.changes, &back.body, |o| o);
            let mut back = Done::new(back.body, changes, back.report.kind());
            back.report.work = work;
            break done.then(back);
        }
        // perf: a second Boolean, where one near shell is cut and another is not.
        asked = rest;
        (less, cut) = without(made, &faces_of(&after, &asked), cx)?;
    };
    Ok(if open { owed(done, cx) } else { done })
}

/// `done` owing the question, on the body as a whole: it says nothing of any edge's accuracy.
pub(crate) fn owed<K>(mut done: Done<K>, cx: &mut Cx<'_>) -> Done<K> {
    let mark = cx.scratch.owed_mark();
    cx.scratch.owe(Owed::EditPairs, None);
    let mut warnings = core::mem::take(&mut done.report.warnings);
    warnings.extend(note_owed(&mut done.body, cx.scratch, mark).unwrap_or_default());
    done.report.warnings = marked(warnings, &done.body);
    done
}
