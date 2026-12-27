// Written for solidcorex. Apache-2.0.
//! A one-sided lens whose walls pass through each other along more than one face of one of
//! them (PF1283): the meet of the two walls carried along a chain of the other wall's faces.
//!
//! A box with a hole, its top round, shelled open at its top: the hole's wall moves out to a
//! tube that crosses the step wall standing under the open top (`replace` `step`), and the
//! tube passes through the step wall down to the round below it and through the round back
//! up. The lens on the open face is the tube's arc and the step wall's edge between the
//! crossings, both walls leaving the face on its underside; their meet runs down the step
//! wall, through the round and up the step wall again. The pin leaves this crossing to its
//! merge of the offset faces (`shell_tangent_gap`'s faces joined by the shell's boolean);
//! here the walls are cut as for a lens of one face each ([`super::meet`]), along the chain:
//!
//! - **Junctions.** The meet passes from the chained wall to a face across one of its edges
//!   where that edge meets the single wall's surface: the edge's hits on that surface, the
//!   nearest each of its ends ([`Work::hit`]), kept where they lie inside the edge.
//! - **Legs.** Between two of the lens's ends and junctions, a leg is a run of the section of
//!   the single wall and one face of the chain, through both points, lying on both faces'
//!   regions at its middle and leaving the lens's face on the walls' side (as
//!   [`super::meet`] holds its path). The meet is the one run of legs from the lens's first
//!   end to its second, each point once; two such runs leave the lens not built.
//! - **Cut.** Each junction cuts its edge, and the part of an edge between two junctions
//!   joined by a leg on the face across it goes, the leg standing in its place. The single
//!   wall's run through the lens runs along the whole meet; each face of the chain loses its
//!   runs through the lens and the edge parts that go, and takes the legs on it. A face whose
//!   one loop so comes apart (the step wall, cut through by the tube) is that many faces.
//!
//! Not built (the lens is left as it is, for the caller's check to refuse): walls leaving on
//! opposite sides, a chain more than one face past the wall that bounds the lens, two
//! junctions of a leg on different edges, an edge hanging into the lens, and a face of the
//! chain with holes whose loops come apart.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::loop_chain::{Fork, closed_chains};
use scx_brep::{Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, LoopRecord, Origin, VertexId};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::invert::Inversion;
use scx_num::vector3d::{Point3, Vec3};

use super::{Piece, absent, on_walls, unwritten};
use crate::error::LocalError;
use crate::replace::{NewCurve, Work};

/// A point the meet passes: one of the lens's ends, or a junction (an edge of the chained wall
/// cut where it meets the single wall's surface).
#[derive(Clone, Copy)]
enum Node {
    End(usize),
    Junction(usize),
}

/// Where the meet passes from one face of the chain to the next.
struct Junction {
    edge: EdgeId,
    t: f64,
    at: Point3,
    /// The face across `edge` from the chained wall.
    across: FaceId,
}

/// A state of the search for the meet: the point reached, the legs taken (each with its
/// direction) and the points passed.
type State = (usize, Vec<(usize, bool)>, BTreeSet<usize>);

/// A run of the meet on one face of the chain, between two of its points.
struct Leg {
    from: Node,
    to: Node,
    on: FaceId,
    pieces: Vec<Piece>,
}

/// The meet of a lens's single wall (`walls[single]`) and the chain of faces from its other
/// wall, as legs from `ends[0]` to `ends[1]` with the junctions they pass (module docs);
/// `None` where no one run joins them.
pub(super) struct Chained {
    single: FaceId,
    junctions: Vec<Junction>,
    legs: Vec<Leg>,
}

/// The chained meet of the lens (module docs), the chain on either wall; `None` where neither
/// or both give one.
#[allow(clippy::too_many_arguments)]
pub(super) fn meet_chain(
    work: &mut Work<'_, '_>,
    draft: &Draft,
    f: FaceId,
    walls: [FaceId; 2],
    named: EdgeId,
    ends: [VertexId; 2],
    side: f64,
    outward: Vec3,
) -> Result<Option<Chained>, LocalError> {
    let mut found = None;
    for single in 0..2 {
        let (Some(&s), Some(&c)) = (walls.get(single), walls.get(1 - single)) else {
            return Ok(None);
        };
        if let Some(ch) = chain_on(work, draft, f, [s, c], named, ends, side, outward)? {
            if found.is_some() {
                return Ok(None);
            }
            found = Some(ch);
        }
    }
    Ok(found)
}

/// [`meet_chain`] with the chain on `c`, the single wall `s`.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn chain_on(
    work: &mut Work<'_, '_>,
    draft: &Draft,
    f: FaceId,
    [s, c]: [FaceId; 2],
    named: EdgeId,
    ends: [VertexId; 2],
    side: f64,
    outward: Vec3,
) -> Result<Option<Chained>, LocalError> {
    let corners = work.work_box(&BTreeSet::new())?;
    let single = work.surface_of(s)?.clone();
    let (Some(a), Some(b)) = (draft.vertex(ends[0]), draft.vertex(ends[1])) else {
        return Ok(None);
    };
    let pts = [a.record().point, b.record().point];
    let tol = work.tol;
    // The faces across the chained wall's edges, and the junctions on those edges.
    let face = draft.face(c).ok_or_else(|| absent(c.into()))?;
    let mut across: Vec<(EdgeId, FaceId)> = Vec::new();
    for lp in &face.record().loops {
        for u in &lp.uses {
            let e = draft.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            if e.fins().len() != 2 {
                continue;
            }
            if let Some(fin) = e.fins().find(|x| x.face != c)
                && fin.face != f
                && fin.face != s
                && fin.face != c
            {
                across.push((u.edge, fin.face));
            }
        }
    }
    let mut junctions: Vec<Junction> = Vec::new();
    for &(e, g) in &across {
        let geom = draft.edge(e).ok_or_else(|| absent(e.into()))?.geometry();
        let EdgeShape::Curve { curve, interval } = &geom.shape else {
            continue;
        };
        let ends_e = [curve.point(interval.min()), curve.point(interval.max())];
        for near in ends_e {
            let Some(p) = work.hit(curve, &single, near, &corners)? else {
                continue;
            };
            let foot = match work
                .feet
                .invert(curve, p, Some(interval), work.budget, work.stop)?
            {
                Inversion::Inside(foot) if foot.distance <= tol => foot,
                _ => continue,
            };
            if ends_e.iter().any(|q| q.distance(p) <= tol)
                || pts.iter().any(|q| q.distance(p) <= tol)
                || junctions.iter().any(|j| j.at.distance(p) <= tol)
            {
                continue;
            }
            junctions.push(Junction {
                edge: e,
                t: foot.at,
                at: p,
                across: g,
            });
        }
    }
    if junctions.is_empty() {
        return Ok(None);
    }
    let point = |n: Node| match n {
        Node::End(k) => pts.get(k).copied(),
        Node::Junction(k) => junctions.get(k).map(|j| j.at),
    };
    // The legs: on the chained wall between any two points, on a face across it between two
    // junctions on its edges.
    let mut nodes: Vec<Node> = vec![Node::End(0), Node::End(1)];
    nodes.extend((0..junctions.len()).map(Node::Junction));
    let mut faces: Vec<FaceId> = vec![c];
    for j in &junctions {
        if !faces.contains(&j.across) {
            faces.push(j.across);
        }
    }
    let mut legs: Vec<Leg> = Vec::new();
    for &g in &faces {
        let pieces = match work.section(named, s, g, &corners) {
            Ok(NewCurve::Pieces(pieces, _)) => pieces,
            Ok(_) | Err(LocalError::Unsupported(_)) => return Ok(None),
            Err(e) => return Err(e),
        };
        let here: Vec<Node> = nodes
            .iter()
            .copied()
            .filter(|&n| match n {
                Node::End(_) => g == c,
                Node::Junction(k) => junctions.get(k).is_some_and(|j| g == c || j.across == g),
            })
            .collect();
        for (i, &u) in here.iter().enumerate() {
            for &v in here.iter().skip(i + 1) {
                let (Some(pu), Some(pv)) = (point(u), point(v)) else {
                    return Ok(None);
                };
                for run in runs(work, &pieces, pu, pv)? {
                    let leaves = |(cv, iv, _): &Piece| {
                        (cv.point(iv.mid()) - pts[0]).dot(outward) * side > 0.0
                    };
                    if run.iter().all(leaves) && on_walls(work, &[s, g], &run)? {
                        legs.push(Leg {
                            from: u,
                            to: v,
                            on: g,
                            pieces: run,
                        });
                    }
                }
            }
        }
    }
    // The one run of legs from the first end to the second.
    let key = |n: Node| match n {
        Node::End(k) => k,
        Node::Junction(k) => 2 + k,
    };
    let mut found: Option<Vec<(usize, bool)>> = None;
    let mut stack: Vec<State> = vec![(0, Vec::new(), BTreeSet::from([0]))];
    while let Some((at, path, seen)) = stack.pop() {
        if at == 1 {
            if found.is_some() {
                return Ok(None);
            }
            found = Some(path);
            continue;
        }
        for (k, leg) in legs.iter().enumerate() {
            let (x, y) = (key(leg.from), key(leg.to));
            let next = if x == at {
                (y, true)
            } else if y == at {
                (x, false)
            } else {
                continue;
            };
            if seen.contains(&next.0) {
                continue;
            }
            let mut p = path.clone();
            p.push((k, next.1));
            let mut s2 = seen.clone();
            s2.insert(next.0);
            stack.push((next.0, p, s2));
        }
    }
    let Some(path) = found else {
        return Ok(None);
    };
    // A chain: at least one leg off the chained wall.
    if path
        .iter()
        .all(|&(k, _)| legs.get(k).is_none_or(|l| l.on == c))
    {
        return Ok(None);
    }
    // The legs in the meet's order (the search's), each turned to run from the first end.
    let mut legs: Vec<Option<Leg>> = legs.into_iter().map(Some).collect();
    let mut chain: Vec<Leg> = Vec::with_capacity(path.len());
    for (k, forward) in path {
        let Some(mut leg) = legs.get_mut(k).and_then(Option::take) else {
            return Ok(None);
        };
        if !forward {
            core::mem::swap(&mut leg.from, &mut leg.to);
            leg.pieces.reverse();
            for p in &mut leg.pieces {
                p.2 = !p.2;
            }
        }
        chain.push(leg);
    }
    Ok(Some(Chained {
        single: s,
        junctions,
        legs: chain,
    }))
}

/// The runs of `pieces` from `pu` to `pv`: on one piece through both, its arc between them,
/// and on a closed piece the arc the other way round too, in two parts.
pub(super) fn runs(
    work: &mut Work<'_, '_>,
    pieces: &[scx_ssi::analytic::IntersectionCurve],
    pu: Point3,
    pv: Point3,
) -> Result<Vec<Vec<Piece>>, LocalError> {
    let tol = work.tol;
    let mut out = Vec::new();
    for c in pieces {
        let at = |p: Point3, work: &mut Work<'_, '_>| -> Result<Option<f64>, LocalError> {
            Ok(
                match work
                    .feet
                    .invert(&c.curve, p, Some(&c.span), work.budget, work.stop)?
                {
                    Inversion::Inside(f) if f.distance <= tol => Some(f.at),
                    _ => None,
                },
            )
        };
        let (Some(tu), Some(tv)) = (at(pu, work)?, at(pv, work)?) else {
            continue;
        };
        let (lo, hi) = (tu.min(tv), tu.max(tv));
        let up = tu < tv;
        if let Some(iv) = Extent1d::new(lo, hi) {
            out.push(vec![(c.curve.clone(), iv, up)]);
        }
        let (s0, s1) = (c.span.min(), c.span.max());
        if c.curve.point(s0).distance(c.curve.point(s1)) <= tol {
            // Round the other way: from `pu` away from `pv` to the piece's end, then on
            // from its start (or the reverse).
            let (Some(a), Some(b)) = (Extent1d::new(hi, s1), Extent1d::new(s0, lo)) else {
                continue;
            };
            out.push(if up {
                vec![(c.curve.clone(), b, false), (c.curve.clone(), a, false)]
            } else {
                vec![(c.curve.clone(), a, true), (c.curve.clone(), b, true)]
            });
        }
    }
    Ok(out)
}

/// The lens `lens` (its edges, and its vertices besides its ends) cut along the chained meet
/// `ch` from `ends[0]` to `ends[1]` (module docs): the faces whose pcurves are to be fitted
/// again, or `None` where the cut is of a kind not built.
pub(super) fn cut_chain(
    draft: &mut Draft,
    lens: &BTreeSet<EdgeId>,
    inner: &BTreeSet<VertexId>,
    ends: [VertexId; 2],
    ch: Chained,
) -> Result<Option<BTreeSet<FaceId>>, LocalError> {
    // No edge may hang into the lens.
    for &v in inner {
        let vx = draft.vertex(v).ok_or_else(|| absent(v.into()))?;
        if vx.edges().any(|e| !lens.contains(&e.id())) {
            return Ok(None);
        }
    }
    // Each junction cuts its edge, in rising order along it.
    let mut per_edge: BTreeMap<EdgeId, Vec<(f64, usize)>> = BTreeMap::new();
    for (k, j) in ch.junctions.iter().enumerate() {
        per_edge.entry(j.edge).or_default().push((j.t, k));
    }
    let mut at_junction: BTreeMap<usize, VertexId> = BTreeMap::new();
    for (&e, cuts) in &mut per_edge {
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut rest = e;
        for &(t, k) in cuts.iter() {
            let Ok((v, next)) = draft.split_edge(rest, t) else {
                return Ok(None);
            };
            if let Some(j) = ch.junctions.get(k) {
                draft.vertex_mut(v).ok_or_else(|| absent(v.into()))?.point = j.at;
            }
            at_junction.insert(k, v);
            rest = next;
        }
    }
    let vertex = |n: Node| match n {
        Node::End(k) => ends.get(k).copied(),
        Node::Junction(k) => at_junction.get(&k).copied(),
    };
    // The meet's edges, along its vertex chain, each with the face of the chain it lies on.
    let mut chain: Vec<VertexId> = Vec::new();
    let mut along: Vec<(EdgeId, bool, FaceId)> = Vec::new();
    let mut gone: BTreeSet<EdgeId> = lens.clone();
    for leg in ch.legs {
        let (Some(a), Some(b)) = (vertex(leg.from), vertex(leg.to)) else {
            return Ok(None);
        };
        // Off the chained wall, the leg stands in for the part of the edge between its
        // junctions: one edge between the two vertices on the face across.
        if let (Node::Junction(x), Node::Junction(y)) = (leg.from, leg.to)
            && let (Some(jx), Some(jy)) = (ch.junctions.get(x), ch.junctions.get(y))
            && jx.across == leg.on
        {
            if jx.edge != jy.edge {
                return Ok(None);
            }
            let Some(part) = draft
                .vertex(a)
                .ok_or_else(|| absent(a.into()))?
                .edges()
                .map(scx_brep::Edge::id)
                .find(|&e| {
                    draft.edge(e).is_some_and(|g| {
                        let [p, q] = g.geometry().ends;
                        (p == a && q == b) || (p == b && q == a)
                    })
                })
            else {
                return Ok(None);
            };
            gone.insert(part);
        }
        if chain.is_empty() {
            chain.push(a);
        }
        let count = leg.pieces.len();
        for (i, (curve, interval, forward)) in leg.pieces.into_iter().enumerate() {
            let Some(&from) = chain.last() else {
                return Ok(None);
            };
            let to = if i + 1 == count {
                b
            } else {
                let p = curve.point(if forward {
                    interval.max()
                } else {
                    interval.min()
                });
                let v = draft.add_vertex(scx_brep::VertexRecord::new(p))?;
                if draft.derive(v, Origin::Free).is_err() {
                    return Ok(None);
                }
                v
            };
            let m = draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve { curve, interval },
                if forward { [from, to] } else { [to, from] },
            ))?;
            if draft.derive(m, Origin::Free).is_err() {
                return Ok(None);
            }
            along.push((m, forward, leg.on));
            chain.push(to);
        }
    }
    if chain.first() != ends.first() || chain.last() != ends.get(1) {
        return Ok(None);
    }
    // Each face's runs through the lens and the parts that go now run along the legs on it
    // (the single wall along all of them).
    let mut fitted: BTreeSet<FaceId> = BTreeSet::new();
    let mut walls: Vec<FaceId> = vec![ch.single];
    for &(_, _, g) in &along {
        if !walls.contains(&g) {
            walls.push(g);
        }
    }
    for wall in walls {
        let rec = draft.face(wall).ok_or_else(|| absent(wall.into()))?;
        let record = rec.record().clone();
        let mine = |g: FaceId| wall == ch.single || g == wall;
        let Some(loops) = rerouted_on(draft, &record.loops, &gone, &chain, &along, &mine) else {
            return Ok(None);
        };
        let mut cycles: Vec<Vec<EdgeUse>> = Vec::new();
        for lp in loops {
            let Some(c) = cycles_of(draft, lp) else {
                return Ok(None);
            };
            cycles.extend(c);
        }
        if cycles.len() == record.loops.len() {
            draft
                .edit_face(wall, |rec| {
                    rec.loops = cycles.into_iter().map(LoopRecord::new).collect();
                })
                .ok_or_else(|| absent(wall.into()))?;
            fitted.insert(wall);
            continue;
        }
        // A face of one loop that comes apart: each loop its own face.
        if record.loops.len() != 1 {
            return Ok(None);
        }
        let mut each = cycles.into_iter();
        let Some(first) = each.next() else {
            return Ok(None);
        };
        draft
            .edit_face(wall, |rec| rec.loops = vec![LoopRecord::new(first)])
            .ok_or_else(|| absent(wall.into()))?;
        fitted.insert(wall);
        for lp in each {
            let mut part = record.clone();
            part.loops = vec![LoopRecord::new(lp)];
            let new = draft.add_face(part)?;
            if draft.derive(new, Origin::Face(wall)).is_err() {
                return Ok(None);
            }
            fitted.insert(new);
        }
    }
    for e in &gone {
        if draft.edge(*e).is_some_and(|x| !x.is_wire()) {
            return Ok(None);
        }
        draft.remove_edge(*e);
    }
    for &v in inner {
        if draft.vertex(v).is_some_and(|x| x.edges().next().is_none()) {
            draft.remove_vertex(v);
        }
    }
    Ok(Some(fitted))
}

/// `loops` with each run of uses of `gone` replaced by the meet's edges `along` that `mine`
/// takes, between the run's first and last vertices found on the meet's vertex `chain`
/// (as [`super::rerouted`], with only some of the meet's edges); the uses so left may not
/// close one loop (a face that comes apart, [`cycles_of`]). `None` where a run does not
/// start and end on the chain.
fn rerouted_on(
    draft: &Draft,
    loops: &[LoopRecord],
    gone: &BTreeSet<EdgeId>,
    chain: &[VertexId],
    along: &[(EdgeId, bool, FaceId)],
    mine: &dyn Fn(FaceId) -> bool,
) -> Option<Vec<Vec<EdgeUse>>> {
    let span = |u: &EdgeUse| -> Option<[VertexId; 2]> {
        let [a, b] = draft.edge(u.edge)?.geometry().ends;
        Some(if u.sense == Sense::Forward {
            [a, b]
        } else {
            [b, a]
        })
    };
    let mut out = Vec::with_capacity(loops.len());
    for lp in loops {
        let n = lp.uses.len();
        let hit = |u: &EdgeUse| gone.contains(&u.edge);
        if !lp.uses.iter().any(hit) {
            out.push(lp.uses.clone());
            continue;
        }
        let start = (0..n).find(|&i| {
            lp.uses.get(i).is_some_and(hit) && !lp.uses.get((i + n - 1) % n).is_some_and(hit)
        })?;
        let mut turned = lp.uses.clone();
        turned.rotate_left(start);
        let mut uses: Vec<EdgeUse> = Vec::with_capacity(n);
        let mut rest = turned.as_slice();
        while let Some(first) = rest.first() {
            if !hit(first) {
                uses.push(first.clone());
                rest = rest.get(1..)?;
                continue;
            }
            let len = rest.iter().take_while(|u| hit(u)).count();
            let [from, _] = span(first)?;
            let [_, to] = span(rest.get(len - 1)?)?;
            rest = rest.get(len..)?;
            let a = chain.iter().position(|&v| v == from)?;
            let b = chain.iter().position(|&v| v == to)?;
            if a == b {
                return None;
            }
            let (lo, hi) = (a.min(b), a.max(b));
            let mut run: Vec<EdgeUse> = along
                .get(lo..hi)?
                .iter()
                .filter(|&&(_, _, g)| mine(g))
                .map(|&(m, forward, _)| {
                    let sense = if (a < b) == forward {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    EdgeUse::new(m, sense, unwritten())
                })
                .collect();
            if b < a {
                run.reverse();
            }
            uses.extend(run);
        }
        out.push(uses);
    }
    Some(out)
}

/// The closed loops `uses` fall into: its runs where each use's end is the next one's start,
/// in its order (a seam's vertex passed twice stays in its place), each run then joined to
/// the one that starts where it ends. `None` where they do not close so, or two runs start
/// at one vertex.
fn cycles_of(draft: &Draft, uses: Vec<EdgeUse>) -> Option<Vec<Vec<EdgeUse>>> {
    let span = |u: &EdgeUse| -> Option<[VertexId; 2]> {
        let [a, b] = draft.edge(u.edge)?.geometry().ends;
        Some(if u.sense == Sense::Forward {
            [a, b]
        } else {
            [b, a]
        })
    };
    let mut all: Vec<(EdgeUse, [VertexId; 2])> = uses
        .into_iter()
        .map(|u| span(&u).map(|s| (u, s)))
        .collect::<Option<_>>()?;
    let n = all.len();
    let joins = |i: usize, all: &[(EdgeUse, [VertexId; 2])]| -> bool {
        match (all.get(i), all.get((i + 1) % n)) {
            (Some((_, a)), Some((_, b))) => a[1] == b[0],
            _ => false,
        }
    };
    // Turned to start just after a break, where there is one.
    let Some(cut) = (0..n).find(|&i| !joins(i, &all)) else {
        return (n > 0).then(|| vec![all.into_iter().map(|(u, _)| u).collect()]);
    };
    all.rotate_left((cut + 1) % n);
    let mut runs: Vec<(Vec<EdgeUse>, [VertexId; 2])> = Vec::new();
    for (k, (u, s)) in all.iter().enumerate() {
        match runs.last_mut() {
            Some((run, ends)) if k > 0 && joins(k - 1, &all) => {
                run.push(u.clone());
                ends[1] = s[1];
            }
            _ => runs.push((vec![u.clone()], *s)),
        }
    }
    let spans: Vec<[VertexId; 2]> = runs.iter().map(|(_, s)| *s).collect();
    let mut out = Vec::new();
    for c in closed_chains(&spans, Fork::Refused)? {
        let mut lp = Vec::new();
        for i in c {
            lp.append(&mut runs.get_mut(i)?.0);
        }
        out.push(lp);
    }
    Some(out)
}
