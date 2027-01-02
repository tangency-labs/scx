// Written for solidcorex. Apache-2.0.
//! The open shells of one surface model that are one skin in pieces: a part written as an
//! `OPEN_SHELL` for each of its faces, or for each half of it, in one `SHELL_BASED_SURFACE_MODEL`.
//! None of them closes alone, so each would be a sheet, and together they can bound a solid.
//!
//! **Shared edges** ([`joined`]). Shells that each stay open and use the same `EDGE_CURVE`s meet
//! there: the file says so. They are built as one shell, and whether it closes is asked of it as of
//! any other shell of a model (rows PF3605 and PF3606). Side by side in one body they are refused:
//! the faces round such an edge would be in two shells. Where the shell stays open,
//! [`Note::ShellsStayOpen`] says so. A shell that closes by itself keeps to itself.
//!
//! **Edges that only lie on each other.** The file doesn't say that such faces meet, so the body stays
//! the sheet it is written as, and [`Note::OpenEdgesMeet`] names two of them ([`edges_meet`]).
//! A caller that wants them joined asks for it
//! ([`ReadOptions::closing_gaps`](crate::ReadOptions::closing_gaps)). What closes then is a solid
//! ([`sewn`]), and what does not stays a sheet beside it, named the same way ([`stays_open`]). A model
//! of one shell is sewn as the sheet it is, as before: this is about the pieces of one skin.
//!
//! Only the shells of one model are put together. Two models never grow into one body, nor does an
//! open shell beside a `CLOSED_SHELL` of the same model, which is a body of its own
//! ([`crate::skeleton::pieces`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_algo::box_tree::BoxTree;
use scx_base::union_find::Sets;
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, FaceId, Located, Locus};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_p21::Exchange;
use scx_stitch::{StitchError, StitchReport, Want, open_edges};
use scx_surface::{Aim, curve_curve_gap};

use super::{Result, allowance_of, bounds_of, loop_of, may_look, nested, turned, uses_of};
use crate::assemble::{Assembled, sew_on, sew_wanting};
use crate::import::{BuildError, Built, Note};
use crate::{ImportedBody, ShellPlan, ShellRole, SolidOrSheet};

/// A body whose open shells that share edges are one shell.
pub(super) struct Joined {
    pub(super) body: ImportedBody,
    /// Each shell so made: the first of its shells, and how many they are.
    made: Vec<(u64, usize)>,
}

/// `body` with the shells that stay open alone and share an `EDGE_CURVE` made one shell, where the
/// first of them stands; `None` where no two do. So it is by the rules of 0.8.0, and for a face
/// listed twice, whose uses tell nothing of what meets there. A model of `CLOSED_SHELL`s is left as it
/// is and pays nothing: each says that it closes alone.
///
/// # Errors
///
/// [`BuildError::Cancelled`] and [`BuildError::Exhausted`].
pub(super) fn joined(
    ex: &Exchange,
    body: &ImportedBody,
    work: &mut Budget,
    stop: &Stop,
) -> Result<Option<Joined>> {
    let open = body.shells.iter().all(|s| !s.closed);
    if body.shells.len() < 2 || !open || !is_model(body) || body.source.is_as_in_0_8() {
        return Ok(None);
    }
    stop.check().map_err(|_| BuildError::Cancelled)?;
    let mut shell_of = BTreeMap::new();
    for (k, s) in body.shells.iter().enumerate() {
        work.charge(1 + s.faces.len() as u64)
            .map_err(BuildError::Exhausted)?;
        for f in &s.faces {
            if shell_of.insert(f.entity, k).is_some() {
                return Ok(None);
            }
        }
    }
    // Each edge's uses in each shell.
    let mut uses: BTreeMap<u64, BTreeMap<usize, usize>> = BTreeMap::new();
    for (face, bound) in bounds_of(ex, body) {
        stop.check().map_err(|_| BuildError::Cancelled)?;
        work.charge(1).map_err(BuildError::Exhausted)?;
        let (Some((_, l)), Some(&k)) = (loop_of(ex, bound), shell_of.get(&face)) else {
            continue;
        };
        for (edge, _) in uses_of(ex, l) {
            work.charge(1).map_err(BuildError::Exhausted)?;
            *uses.entry(edge).or_default().entry(k).or_default() += 1;
        }
    }
    let open: BTreeSet<usize> = (uses.values().flatten())
        .filter(|&(_, &n)| n == 1)
        .map(|(&k, _)| k)
        .collect();
    let mut sets = Sets::default();
    for by_shell in uses.values() {
        let mut at = by_shell.keys().filter(|&k| open.contains(k));
        if let Some(&first) = at.next() {
            for &k in at {
                sets.join(first, k);
            }
        }
    }
    let of_one: Vec<Vec<usize>> = sets.groups();
    if of_one.is_empty() {
        return Ok(None);
    }
    let mut shells: Vec<ShellPlan> = Vec::with_capacity(body.shells.len());
    let mut at: BTreeMap<usize, usize> = BTreeMap::new();
    for (k, s) in body.shells.iter().enumerate() {
        let of = at.get(&sets.root(k)).and_then(|&i| shells.get_mut(i));
        let Some(first) = of else {
            at.insert(k, shells.len());
            shells.push(s.clone());
            continue;
        };
        let turn = first.reversed != s.reversed;
        first.faces.extend(s.faces.iter().cloned().map(|mut f| {
            f.reversed ^= turn;
            f
        }));
    }
    let made = (of_one.iter())
        .filter_map(|set| Some((body.shells.get(*set.first()?)?.entity, set.len())))
        .collect();
    let body = ImportedBody {
        shells,
        ..body.clone()
    };
    Ok(Some(Joined { body, made }))
}

/// A note for each shell of `joined` that has an open edge in `built`, the body made of it. The body
/// says so and not the file's uses: an edge shorter than the document's zone is a point in it.
///
/// # Errors
///
/// As [`pay`], for the edges and the faces looked through.
pub(super) fn left_open(
    joined: &Joined,
    built: &Built,
    work: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Note>> {
    let faces: usize = joined.body.shells.iter().map(|s| s.faces.len()).sum();
    let more = built.faces.len() + faces;
    pay(2 * built.body.edges().len() + more, work, cx)?;
    let shell_of: BTreeMap<u64, u64> = (joined.body.shells.iter())
        .flat_map(|s| s.faces.iter().map(|f| (f.entity, s.entity)))
        .collect();
    let of_face: BTreeMap<FaceId, u64> = (built.faces.iter())
        .filter_map(|(f, id)| Some((*id, *shell_of.get(f)?)))
        .collect();
    let mut open: BTreeMap<u64, usize> = BTreeMap::new();
    for e in open_edges(&built.body) {
        let fins = built.body.edge(e).into_iter().flat_map(Edge::fins);
        for shell in fins.filter_map(|f| of_face.get(&f.face)) {
            *open.entry(*shell).or_default() += 1;
        }
    }
    let notes = joined.made.iter().filter_map(|&(shell, shells)| {
        let edges = *open.get(&shell)?;
        Some(Note::ShellsStayOpen {
            shell,
            shells,
            edges,
        })
    });
    Ok(notes.collect())
}

/// Whether `body` is a surface model: no shell of it is said to bound material.
fn is_model(body: &ImportedBody) -> bool {
    let of_model = |s: &ShellPlan| matches!(s.role, ShellRole::Model | ShellRole::Surface);
    body.kind == SolidOrSheet::Sheet && body.shells.iter().all(of_model)
}

/// `body` sewn from its faces `exploded` ([`sew_on`]). Each connected set of the faces of a surface
/// model of several shells that closes is a solid, whatever else stays open; one read as the surface
/// it is ([`ShellRole::Surface`]) stays one. Where a set that closes is no solid, as one of no volume, or
/// where nothing tells whether one in another is its hollow, the model is the sheet of all its faces,
/// and [`Note::ClosedNotSolid`] says so.
///
/// # Errors
///
/// As [`sew_on`].
// perf: a second stitch, of a model whose faces close and are refused as a solid only
pub(super) fn sewn(
    body: &ImportedBody,
    exploded: &Brep,
    parts: Assembled,
    join: f64,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<(Brep, Assembled, StitchReport)> {
    let model = body.kind == SolidOrSheet::Sheet
        && body.shells.len() > 1
        && body.shells.iter().all(|s| s.role == ShellRole::Model)
        && !body.source.is_as_in_0_8();
    if !model {
        return sew_on(exploded, parts, body.kind, join, cx, work);
    }
    let (mark, before) = (cx.scratch.owed_mark(), cx.scratch.overruns());
    let kept = parts.clone();
    let face = match sew_wanting(exploded, parts, Want::EachClosed, join, cx, work) {
        Ok(mut made) => match doubtful(body, &made.0, &made.1, work, cx)? {
            None => {
                let more = at_an_edge_of_more(body.entity, &made.0, &made.1, work, cx)?;
                made.1.notes.extend(more);
                return Ok(made);
            }
            Some(face) => Some(face),
        },
        Err(BuildError::Stitch(why @ (StitchError::Unsupported(_) | StitchError::Refused(_)))) => {
            // A step that ran out of work may name another cause.
            if cx.scratch.overruns() > before {
                return Err(nested::exhausted(cx));
            }
            let at = why.loci().into_iter().find_map(|l| match l {
                Locus::Entity(Entity::Face(f)) => Some(f),
                _ => None,
            });
            // As long as the search for it is paid, like every other look a refusal asks for.
            pay(kept.faces.len(), work, cx)?;
            at.and_then(|f| kept.faces.iter().find(|x| x.1 == f).map(|x| x.0))
        }
        Err(e) => return Err(e),
    };
    drop(cx.scratch.take_owed(mark));
    let mut made = sew_on(exploded, kept, body.kind, join, cx, work)?;
    made.1.notes.push(Note::ClosedNotSolid {
        body: body.entity,
        face,
    });
    Ok(made)
}

/// A face of a hollow of `built` that the file does not tell to be one. The stitch takes every set of
/// faces inside another for a hollow. In a model it is one only where it faces into its own space, as
/// the one round it faces out of the material ([`crate::assemble::hollows`]): every face of the two
/// then looks away from the material, or, turned as a whole, every one into it.
///
/// # Errors
///
/// As [`pay`], for the faces looked through.
fn doubtful(
    body: &ImportedBody,
    built: &Brep,
    parts: &Assembled,
    work: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<u64>> {
    // The plans, the faces made and where each came from, and the faces again at the hollows.
    pay(4 * built.faces().len(), work, cx)?;
    let reversed: BTreeMap<u64, bool> = (body.shells.iter())
        .flat_map(|s| s.faces.iter().map(|f| (f.entity, s.reversed)))
        .collect();
    let natural: BTreeMap<u64, bool> = (parts.natural.iter())
        .map(|&(f, natural)| (f, natural != reversed.get(&f).copied().unwrap_or(false)))
        .collect();
    let entity: BTreeMap<FaceId, u64> = parts.faces.iter().map(|&(e, f)| (f, e)).collect();
    for region in built.regions().filter(|r| r.is_solid()) {
        if region.shells().count() < 2 {
            continue;
        }
        let mut first = None;
        for (face, _) in region.shells().flat_map(scx_brep::Shell::faces) {
            let Some(&of) = entity.get(&face.id()) else {
                continue;
            };
            let Some(&natural) = natural.get(&of) else {
                continue;
            };
            let inwards = turned::looks_inwards(built, face.id(), natural);
            if *first.get_or_insert(inwards) != inwards {
                return Ok(Some(of));
            }
        }
    }
    Ok(None)
}

/// Where no edge of `built` is open and an edge of it has three faces or more, as the wall between two
/// cells has: [`Note::ClosedNotSolid`], of `body`, at a face there. No set of faces closes on its own across such an edge, so nothing was made
/// solid there.
///
/// # Errors
///
/// As [`pay`], for the edges and the faces looked through.
fn at_an_edge_of_more(
    body: u64,
    built: &Brep,
    parts: &Assembled,
    work: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Note>> {
    pay(2 * built.edges().len(), work, cx)?;
    let Some(edge) = built.edges().find(|e| e.fins().len() > 2) else {
        return Ok(None);
    };
    if !open_edges(built).is_empty() {
        return Ok(None);
    }
    pay(parts.faces.len(), work, cx)?;
    let at = edge.fins().next().map(|f| f.face);
    let of = parts.faces.iter().find(|&&(_, f)| Some(f) == at);
    let face = of.map(|&(entity, _)| entity);
    Ok(Some(Note::ClosedNotSolid { body, face }))
}

/// Pays `n` units of `work` for a look through as many entities, before it is made.
///
/// # Errors
///
/// [`BuildError::Cancelled`] where the stop is set, and [`BuildError::Exhausted`]: neither is taken
/// for what the look would have found.
fn pay(n: usize, work: &mut Budget, cx: &Cx<'_>) -> Result<()> {
    if may_look(n, work, cx.stop) {
        Ok(())
    } else if cx.stop.is_set() {
        Err(BuildError::Cancelled)
    } else {
        Err(nested::exhausted(cx))
    }
}

/// That the gaps of `body`, a surface model sewn as `built`, were not all closed: several of its
/// shells have an open edge still, or faces the file gives different edges were joined beside one.
/// `None` for one shell with the open edges the file leaves it.
///
/// # Errors
///
/// As [`pay`], for the edges and the faces looked through.
pub(super) fn stays_open(
    body: &ImportedBody,
    built: &Built,
    work: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Note>> {
    if !is_model(body) || built.stitch.is_none() {
        return Ok(None);
    }
    pay(built.body.edges().len(), work, cx)?;
    let open: BTreeSet<EdgeId> = open_edges(&built.body).into_iter().collect();
    if open.is_empty() {
        return Ok(None);
    }
    // The edges and their uses, and the faces here and in the plans.
    let more = 2 * built.edges.len() + 2 * built.faces.len();
    pay(2 * built.body.edges().len() + more, work, cx)?;
    // The connected sets of faces with an open edge.
    let mut sets = Sets::default();
    for e in built.body.edges() {
        let mut faces = e.fins().map(|f| f.face);
        if let Some(first) = faces.next() {
            sets.add(first);
            for f in faces {
                sets.join(first, f);
            }
        }
    }
    let fins = |e: EdgeId| built.body.edge(e).into_iter().flat_map(Edge::fins);
    let left: BTreeSet<FaceId> = (open.iter())
        .flat_map(|&e| fins(e))
        .map(|f| sets.root(f.face))
        .collect();
    let of_left = |f: FaceId| left.contains(&sets.root(f));
    let faces: BTreeSet<u64> = (built.faces.iter())
        .filter(|&&(_, f)| of_left(f))
        .map(|&(e, _)| e)
        .collect();
    let mut shells =
        (body.shells.iter()).filter(|s| s.faces.iter().any(|f| faces.contains(&f.entity)));
    let Some(shell) = shells.next().map(|s| s.entity) else {
        return Ok(None);
    };
    let shells = 1 + shells.count();
    let mut of: BTreeMap<EdgeId, u64> = BTreeMap::new();
    let closed_a_gap = built.edges.iter().any(|&(entity, e)| {
        *of.entry(e).or_insert(entity) != entity && fins(e).any(|f| of_left(f.face))
    });
    Ok(
        (shells > 1 || closed_a_gap).then_some(Note::ShellsStayOpen {
            shell,
            shells,
            edges: open.len(),
        }),
    )
}

/// An open edge, as it is looked for among the others.
struct Rim<'a> {
    entity: u64,
    edge: Edge<'a>,
    curve: &'a Curve,
    over: Extent1d,
}

/// Two open edges of `built`, the surface model `body` as the file wrote it, that lie on each other
/// within its allowance and are two in the file, neither of them on a third. They are the first two
/// found, on half of what is left of `work`: where that ends first there is no note, and the body is
/// what it is.
///
/// # Errors
///
/// [`BuildError::Cancelled`] where the stop is set.
// perf: a sheet of a surface model pays one search of its open edges' boxes, and a certified gap for
// two whose ends meet
pub(super) fn edges_meet(
    body: &ImportedBody,
    built: &Built,
    cx: &Cx<'_>,
    work: &mut Budget,
) -> Result<Option<Note>> {
    if built.kind != SolidOrSheet::Sheet || !is_model(body) {
        return Ok(None);
    }
    let mut half = Budget::new(work.remaining() / 2);
    let found = meeting(built, allowance_of(*cx.doc, body), &mut half, cx.stop);
    work.record(half.used().min(half.limit()));
    // A search that was stopped has found nothing, and says nothing of the edges.
    cx.stop.check().map_err(|_| BuildError::Cancelled)?;
    Ok(found.map(|(edge, with)| Note::OpenEdgesMeet { edge, with }))
}

/// [`edges_meet`] within `tol`.
fn meeting(built: &Built, tol: f64, budget: &mut Budget, stop: &Stop) -> Option<(u64, u64)> {
    // The body's edges with the file's, and the open ones again.
    budget.charge(1 + built.body.edges().len() as u64).ok()?;
    let open = open_edges(&built.body);
    budget.charge(open.len() as u64).ok()?;
    if open.len() < 2 {
        return None;
    }
    let of: BTreeMap<EdgeId, u64> = built.edges.iter().map(|&(e, id)| (id, e)).collect();
    let (rims, boxes): (Vec<Rim<'_>>, Vec<_>) = (open.iter())
        .filter_map(|&e| {
            let edge = built.body.edge(e)?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return None;
            };
            let rim = Rim {
                entity: *of.get(&e)?,
                edge,
                curve,
                over: *interval,
            };
            Some((rim, edge.curve_box()?))
        })
        .unzip();
    let go_on = || {
        stop.check().ok()?;
        budget.charge(1).ok()
    };
    let pairs = BoxTree::new(&boxes).self_pairs_until(tol, {
        let mut go_on = go_on;
        move || go_on().ok_or(())
    });
    // What each edge may lie on, by the ends.
    let mut beside: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (i, j) in pairs.ok()? {
        // (the join paid for each pair)
        stop.check().ok()?;
        let (a, b) = (rims.get(i)?, rims.get(j)?);
        if a.entity != b.entity && ends_meet(&a.edge, &b.edge, tol) {
            beside.entry(i).or_default().push(j);
            beside.entry(j).or_default().push(i);
        }
    }
    // Whether two of them lie on each other, each asked once. What is not decided may be so.
    let mut asked: BTreeMap<(usize, usize), Option<bool>> = BTreeMap::new();
    let mut lie = |i: usize, j: usize, budget: &mut Budget| {
        stop.check().ok()?;
        let key = (i.min(j), i.max(j));
        if let Some(&known) = asked.get(&key) {
            budget.charge(1).ok()?;
            return Some(known);
        }
        let (a, b) = (rims.get(key.0)?, rims.get(key.1)?);
        let mut on = Some(true);
        for (x, y) in [(a, b), (b, a)] {
            let aim = Aim::Against(tol);
            let gap = curve_curve_gap(x.curve, &x.over, y.curve, &y.over, aim, budget, stop);
            match gap.ok().and_then(|g| g.exceeds(tol)) {
                Some(false) => {}
                Some(true) => {
                    on = Some(false);
                    break;
                }
                None => on = None,
            }
        }
        asked.insert(key, on);
        Some(on)
    };
    for (&i, with) in &beside {
        for &j in with.iter().filter(|&&j| j > i) {
            if lie(i, j, budget)? != Some(true) {
                continue;
            }
            let mut alone = true;
            for (at, other) in [(i, j), (j, i)] {
                for &k in beside.get(&at)?.iter().filter(|&&k| k != other) {
                    alone &= lie(at, k, budget)? == Some(false);
                    if !alone {
                        break;
                    }
                }
            }
            if alone {
                return Some((rims.get(i)?.entity, rims.get(j)?.entity));
            }
            // one on several edges is no pair with any other of them
            break;
        }
    }
    None
}

/// Whether the ends of `a` are within `tol` of those of `b`, taken either way. Two edges that close on
/// themselves may start anywhere.
fn ends_meet(a: &Edge<'_>, b: &Edge<'_>, tol: f64) -> bool {
    let closed = |e: &Edge<'_>| e.start().id() == e.end().id();
    if closed(a) || closed(b) {
        return closed(a) && closed(b);
    }
    let near =
        |p: scx_brep::Vertex<'_>, q: scx_brep::Vertex<'_>| p.point().distance(q.point()) <= tol;
    (near(a.start(), b.start()) && near(a.end(), b.end()))
        || (near(a.start(), b.end()) && near(a.end(), b.start()))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};

    use super::*;
    use crate::{ClosedModels, ReadOptions, read};

    /// A stop set while the edges are searched is the caller's stop, and no body without a note.
    /// Work that runs out there is no error: the body is what it is.
    #[test]
    fn a_stop_in_the_search_for_edges_that_meet_is_told() {
        let text = include_str!("../../tests/numbers_of_0_8/cube_in_open_shells.step");
        let ex = scx_p21::parse(text).unwrap().exchange;
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let opts = ReadOptions::default().reading_closed_models(ClosedModels::Surfaces);
        let read = read(&ex, &opts).unwrap();
        let body = &read.bodies[0];
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let built = crate::build_body(&ex, body, &opts, &mut cx).unwrap();
        assert_eq!(built.kind, SolidOrSheet::Sheet);
        let none = edges_meet(body, &built, &cx, &mut Budget::new(1));
        assert!(matches!(none, Ok(None)));
        stop.set();
        let why = edges_meet(body, &built, &cx, &mut Budget::unlimited());
        assert!(matches!(why, Err(BuildError::Cancelled)));
    }
}
