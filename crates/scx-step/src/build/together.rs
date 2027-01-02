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

use super::{Result, allowance_of, each_edge_loop, may_look, nested, turned};
use crate::assemble::{Assembled, sew_on, sew_wanting};
use crate::import::{BuildError, Built, Note};
use crate::{ImportedBody, ShellPlan, ShellRole, SolidOrSheet};

/// A body whose open shells that share edges are one shell.
pub(super) struct Joined {
    pub(super) body: ImportedBody,
    /// A note for each such shell that stays open.
    pub(super) notes: Vec<Note>,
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
    let mut walked = 0;
    each_edge_loop(
        ex,
        body,
        |_, _| true,
        |face, l| {
            walked += l.len() as u64;
            if let Some(&k) = shell_of.get(&face) {
                for &(edge, _) in l {
                    *uses.entry(edge).or_default().entry(k).or_default() += 1;
                }
            }
        },
    );
    work.charge(walked).map_err(BuildError::Exhausted)?;
    stop.check().map_err(|_| BuildError::Cancelled)?;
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
    // The edges each set leaves open, by its first shell.
    let mut left: BTreeMap<usize, usize> = BTreeMap::new();
    for by_shell in uses.values() {
        let mut in_set: BTreeMap<usize, usize> = BTreeMap::new();
        for (&k, &n) in by_shell.iter().filter(|&(&k, _)| sets.contains(k)) {
            *in_set.entry(sets.root(k)).or_default() += n;
        }
        for (root, _) in in_set.into_iter().filter(|&(_, n)| n == 1) {
            *left.entry(root).or_default() += 1;
        }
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
    let notes = (of_one.iter())
        .filter_map(|set| {
            let first = set.first()?;
            Some(Note::ShellsStayOpen {
                shell: body.shells.get(*first)?.entity,
                shells: set.len(),
                edges: *left.get(first)?,
            })
        })
        .collect();
    let body = ImportedBody {
        shells,
        ..body.clone()
    };
    Ok(Some(Joined { body, notes }))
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
        Ok(made) => match doubtful(body, &made.0, &made.1, work, cx)? {
            None => return Ok(made),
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
/// within its allowance and are two in the file. They are asked of the first two found, on half of
/// what is left of `work`: where that ends first there is no note, and the body is what it is.
// perf: a sheet of a surface model pays one search of its open edges' boxes, and a certified gap for
// two whose ends meet
pub(super) fn edges_meet(
    body: &ImportedBody,
    built: &Built,
    cx: &Cx<'_>,
    work: &mut Budget,
) -> Option<Note> {
    if built.kind != SolidOrSheet::Sheet || !is_model(body) {
        return None;
    }
    let mut half = Budget::new(work.remaining() / 2);
    let found = meeting(built, allowance_of(*cx.doc, body), &mut half, cx.stop);
    work.record(half.used().min(half.limit()));
    found.map(|(edge, with)| Note::OpenEdgesMeet { edge, with })
}

/// [`edges_meet`] within `tol`.
fn meeting(built: &Built, tol: f64, budget: &mut Budget, stop: &Stop) -> Option<(u64, u64)> {
    let open = open_edges(&built.body);
    budget.charge(1 + 2 * open.len() as u64).ok()?;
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
    for (i, j) in pairs.ok()? {
        let (a, b) = (rims.get(i)?, rims.get(j)?);
        if a.entity == b.entity || !ends_meet(&a.edge, &b.edge, tol) {
            continue;
        }
        let mut within = |x: &Rim<'_>, y: &Rim<'_>| {
            let gap = curve_curve_gap(
                x.curve,
                &x.over,
                y.curve,
                &y.over,
                Aim::Against(tol),
                budget,
                stop,
            );
            gap.is_ok_and(|g| g.exceeds(tol) == Some(false))
        };
        if within(a, b) && within(b, a) {
            return Some((a.entity, b.entity));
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
