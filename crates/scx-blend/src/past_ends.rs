// Written for solidcorex. Apache-2.0.
//! An End whose cut reaches past another blend's End, built in two passes (row `PF2326`).
//!
//! Asked edge `E` ends at vertex `v`, asked edge `E'` at vertex `w`, and an edge `x` that
//! is not asked runs from `v` to `w` (TG89: the cove's edge ends at the step, the edge above
//! the slope at the slope edge's far vertex, and `x` is the slope edge). Where `E`'s round,
//! cut by the faces round `v`, crosses `x` past `w`, its cut walks round `w` as well (row
//! `PF1003`, `Ctx::round_far`). With `E'` asked too, the faces round `w` are not the body's:
//! `E'`'s blend ends there and its own end faces take `w`'s place. The cut of `E`'s round
//! then runs over the faces `E'`'s End made, which no per-vertex End of the joint build
//! has.
//!
//! **Passes.** A blend keeps the part's intersection with the material side of its round
//! near its edge, so two blends whose rounds lie on supports the other leaves as they were
//! build the same solid whichever is built first: `E'` first, then `E` on what it left,
//! whose End walks round `w` over `E'`'s End faces. That solid is the intersection of the
//! two blends built alone (TG89 chamfer 1: the meet of the two alone, 18 faces, 44 edges,
//! 28 vertices). The pin builds this joint and merges the round into the body
//! (`make_nx1_corner_topology`'s global merge), keeping a sliver of the part's three faces
//! round `w` that `E`'s round takes (docs/12 `tg89-sliver-at-far-vertex`).
//!
//! **Decided before the build.** By topology (the vertices, and `x` between two of `E`'s
//! end faces, neither a support of `E`), then by `E`'s face geometry alone: its End at `v`
//! cut by a face round `w` that does not hold `v`, the walk round `w`. Only bodies with such
//! a pair of Ends pay the geometry.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};

use crate::geom::FaceEnd;
use crate::plan::BlendAsk;
use crate::{BlendOptions, InsertError, PlanError};

/// Asked edge `e` and its end `v` that no other asked edge meets, where one is.
fn lone_ends(body: &Brep, asked: &[EdgeId], e: EdgeId) -> Vec<VertexId> {
    let Some(edge) = body.edge(e) else {
        return Vec::new();
    };
    let [a, b] = edge.ends();
    if a == b {
        return Vec::new();
    }
    [a, b]
        .into_iter()
        .filter(|&v| {
            body.vertex(v)
                .is_some_and(|x| x.edges().all(|o| o.id() == e || !asked.contains(&o.id())))
        })
        .collect()
}

/// The faces round vertex `v`.
fn faces_at(body: &Brep, v: VertexId) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = body.vertex(v).map_or_default(|x| {
        x.edges()
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect()
    });
    out.sort_unstable();
    out.dedup();
    out
}

/// Whether edge `e`'s End at `v`, asked alone as `ask` asks it, is cut by a face that holds
/// one of `far` and not `v`: its cut walks round that far vertex of an end face's edge.
fn walks_past(
    body: &Brep,
    ask: &BlendAsk,
    e: EdgeId,
    v: VertexId,
    far: &[VertexId],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let alone = [BlendAsk {
        edges: vec![e],
        size: ask.size.clone(),
        section: ask.section,
    }];
    let mut budget = cx.budget();
    let tolerance = cx.doc.resolution().approx();
    let plan = match crate::plan::plan(body, &alone, tolerance, &mut budget, cx.stop) {
        Ok(p) => p,
        Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(PlanError::Stopped) => return Err(InsertError::Stopped),
        // a plan that does not read: the joint build answers as before
        Err(_) => return Ok(false),
    };
    if plan.chains().len() != 1 {
        return Ok(false);
    }
    let faces = crate::geom::faces(body, &plan, 0, tolerance, opts.fit, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used());
    let faces = match faces {
        Ok(f) => f,
        Err(crate::GeomError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(crate::GeomError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(false),
    };
    let round_v = faces_at(body, v);
    let round_far: Vec<FaceId> = far.iter().flat_map(|&w| faces_at(body, w)).collect();
    Ok(faces.iter().flat_map(|f| f.ends.iter()).any(|end| {
        matches!(end, FaceEnd::Cuts { vertex, faces, spoke: None, .. }
            if *vertex == v
                && faces.iter().any(|f| !round_v.contains(f) && round_far.contains(f)))
    }))
}

/// The two passes of `asks` where an End's cut reaches past another asked edge's End (the
/// module docs): every other asked edge first, then the edges whose Ends reach past; `None`
/// where no End does.
///
/// # Errors
///
/// A spent budget or a stop while `E`'s geometry is read.
pub(crate) fn passes(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<Vec<BlendAsk>>>, InsertError> {
    if !opts.setbacks.is_empty() {
        return Ok(None);
    }
    let asked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    if asked.len() < 2 {
        return Ok(None);
    }
    // the asked edges, each with its ask and its lone ends
    let ends: Vec<(EdgeId, usize, Vec<VertexId>)> = asks
        .iter()
        .enumerate()
        .flat_map(|(i, a)| a.edges.iter().map(move |&e| (e, i)))
        .map(|(e, i)| (e, i, lone_ends(body, &asked, e)))
        .collect();
    let mut later: Vec<EdgeId> = Vec::new();
    for (e, i, at) in &ends {
        // the asked edge's own faces, its round's supports
        let supports: Vec<FaceId> = body
            .edge(*e)
            .map_or_default(|x| x.fins().map(|f| f.face).collect());
        for &v in at {
            // the far ends of edges not asked from `v`, between two end faces (neither a
            // support), that are another asked edge's lone end
            let far: Vec<VertexId> = body.vertex(v).map_or_else(Vec::new, |x| {
                x.edges()
                    .filter(|o| {
                        !asked.contains(&o.id()) && o.fins().all(|f| !supports.contains(&f.face))
                    })
                    .map(|o| match o.ends() {
                        [a, b] if a == v => b,
                        [a, _] => a,
                    })
                    .filter(|&w| w != v && ends.iter().any(|(f, _, fw)| f != e && fw.contains(&w)))
                    .collect()
            });
            if far.is_empty() || later.contains(e) {
                continue;
            }
            let Some(ask) = asks.get(*i) else { continue };
            if walks_past(body, ask, *e, v, &far, opts, cx)? {
                later.push(*e);
            }
        }
    }
    if later.is_empty() {
        return Ok(None);
    }
    let split = |keep: &dyn Fn(EdgeId) -> bool| -> Vec<BlendAsk> {
        asks.iter()
            .filter_map(|a| {
                let edges: Vec<EdgeId> = a.edges.iter().copied().filter(|&e| keep(e)).collect();
                (!edges.is_empty()).then(|| BlendAsk {
                    edges,
                    size: a.size.clone(),
                    section: a.section,
                })
            })
            .collect()
    };
    let first = split(&|e| !later.contains(&e));
    let second = split(&|e| later.contains(&e));
    if first.is_empty() {
        return Ok(None);
    }
    Ok(Some(vec![first, second]))
}
