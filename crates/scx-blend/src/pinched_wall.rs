// Written for solidcorex. Apache-2.0.
//! A round's chain through a vertex where its side wall has no height, planned so that the
//! rounds either side of the vertex are built in turns (row `PF4911`, the pin's
//! `blend::pinched_wall`, #27832).
//!
//! A window's side wall `W` (a plane) that a joined ridge just reaches: along `W` the
//! ridge's two faces `L` and `T` rise to its top, and the top ends on the wall at a point `V`
//! of the edge between the wall and the front face `F`. The wall is left in two parts, `W1`
//! and `W2`, in one plane, that only touch at `V` (two faces, or one face whose outline
//! touches itself there): between them it has no height. Five edges meet at `V`: the two
//! pieces of the wall's edge with `F` (`F`/`W1` and `F`/`W2`, running on into each other),
//! the wall's edges with the ridge (`W1`/`L` and `W2`/`T`) and the ridge (`L`/`T`).
//!
//! A round along the wall's edge passes `V`, where its rail on the wall has no face to roll
//! on: no corner kind builds a vertex of five edges with two of them blended, and no smaller
//! radius fits, since the room on the wall goes to nothing at `V`. Each half of the chain,
//! rounded alone, ends at `V` as the ordinary End of one edge does: its rail on the wall
//! ends where it meets the ridge's face (`L` or `T`), and that face, carried on behind the
//! wall, closes the round. So the two halves are two blends, each ending on the ridge's
//! face on its side; the second rounds what the first left, and either may go first (the
//! caller tries both orders, the pin's `pinched_wall_in_turns`).
//!
//! **What is planned** ([`plan`]). A vertex of exactly five edges, each between two faces
//! and none closed, two of them picked. The two picked edges are not concave, share one face
//! (`F`) and run on into each other at the vertex (within the caller's angle); their other
//! faces (`W1`, `W2`) are plane faces in one plane, facing one way (or one plane face), with
//! no edge between them at the vertex; the three edges not picked lie off `F`, one on `W1`,
//! one on `W2`, both concave (the ridge stands on the wall; a groove cut into it is not
//! planned), the third on neither. Anything else is not planned and is blended as before.
//!
//! **The turns.** Picked edges that share a vertex other than a planned one are built in one
//! turn (a chain, with its corners); the two picked edges at a planned vertex are built in
//! different turns. The turns are two: a colouring of the chains over the planned vertices,
//! breadth first in the picks' order. Where they cannot be coloured so (the chain closes on
//! itself through other vertices), nothing is planned.

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Accuracy;
use scx_num::vector3d::Point3;

use crate::PlanError;
use crate::plan::{Bend, Character, character};
use crate::touching_faces::{End, angle, leaving, outward};

/// A vertex of the chain where its side wall has no height (module docs).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Pinch {
    /// `V`.
    pub(crate) vertex: VertexId,
    /// `V`'s point.
    pub(crate) at: Point3,
    /// The two picked edges that meet at `V`, as places in the picked edges.
    pub(crate) edges: [usize; 2],
}

/// The plan: the planned vertices, and each picked edge's turn (0 or 1).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct PinchedWall {
    /// The vertices where the wall has no height, in the order they were found.
    pub(crate) pinches: Vec<Pinch>,
    /// Per picked edge, the turn it is built in.
    pub(crate) turn_of: Vec<usize>,
}

/// The two faces of a manifold open edge; `None` for any other edge (the pin's `two_faces`).
fn two_faces(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    let edge = body.edge(e)?;
    if edge.start().id() == edge.end().id() {
        return None;
    }
    let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    match fins[..] {
        [f, g] if f != g => Some([f, g]),
        _ => None,
    }
}

/// `e`'s end at `v`, for [`leaving`].
fn end_at(body: &Brep, e: EdgeId, v: VertexId) -> Option<End> {
    let edge = body.edge(e)?;
    Some(End {
        edge: e,
        start: edge.start().id() == v,
    })
}

/// Whether `v` is a vertex the module plans (module docs, "What is planned"), for the picked
/// edges `first` and `second` that meet there: the wall's two edges with the ridge's faces
/// there, or `None` (the pin's `pinched_at`). The edges' convexity is asked by the caller.
#[allow(clippy::too_many_arguments)]
fn pinched_at(
    body: &Brep,
    v: VertexId,
    first: EdgeId,
    second: EdgeId,
    tangent: f64,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<EdgeId>>, PlanError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(None);
    };
    let edges: Vec<EdgeId> = vertex.edges().map(scx_brep::Edge::id).collect();
    if edges.len() != 5 {
        return Ok(None);
    }
    let mut sides: Vec<(EdgeId, [FaceId; 2])> = Vec::with_capacity(5);
    for &e in &edges {
        let Some(faces) = two_faces(body, e) else {
            return Ok(None);
        };
        sides.push((e, faces));
    }
    let faces_of = |e: EdgeId| sides.iter().find(|&&(x, _)| x == e).map(|&(_, f)| f);
    let (Some(fa), Some(fb)) = (faces_of(first), faces_of(second)) else {
        return Ok(None);
    };
    // the face the two edges share and nothing else at the vertex bounds (`F`), and each
    // edge's other face, the wall's: one face whose outline touches itself at the vertex, or
    // two that only touch there
    let mut wall = None;
    for shared in fa {
        if !fb.contains(&shared) {
            continue;
        }
        let other = |faces: [FaceId; 2]| {
            if faces[0] == shared {
                faces[1]
            } else {
                faces[0]
            }
        };
        let (w1, w2) = (other(fa), other(fb));
        // the three edges not picked: off the shared face, one on each side of the wall, the
        // third on neither, so the wall's two sides share no edge here
        let (mut on_first, mut on_second, mut on_neither, mut off) = (0, 0, 0, true);
        let mut on_wall = Vec::with_capacity(2);
        for &(e, faces) in &sides {
            if e == first || e == second {
                continue;
            }
            if faces.contains(&shared) {
                off = false;
            }
            match (faces.contains(&w1), faces.contains(&w2)) {
                (true, true) if w1 == w2 => on_first += 1,
                (true, true) => off = false,
                (true, false) => on_first += 1,
                (false, true) => on_second += 1,
                (false, false) => {
                    on_neither += 1;
                    continue;
                }
            }
            on_wall.push(e);
        }
        let split = if w1 == w2 {
            (on_first, on_second) == (2, 0)
        } else {
            (on_first, on_second) == (1, 1)
        };
        if off && split && on_neither == 1 {
            wall = Some((w1, w2, on_wall));
            break;
        }
    }
    let Some((w1, w2, on_wall)) = wall else {
        return Ok(None);
    };
    // the wall: plane faces in one plane, facing one way
    let (Some((p1, n1)), Some((p2, n2))) = (
        outward(body, w1, acc, budget, stop)?,
        outward(body, w2, acc, budget, stop)?,
    ) else {
        return Ok(None);
    };
    let at = vertex.point();
    let tol = body.resolution().approx().mm();
    let off_plane = |p: &scx_surface::Plane, n| (at - p.frame().origin()).dot(n);
    let one_plane = angle(n1, n2) < tangent
        && off_plane(&p1, n1).abs() <= tol
        && off_plane(&p2, n2).abs() <= tol;
    if !one_plane {
        return Ok(None);
    }
    // the picked edges run on into each other
    let leaves = |e: EdgeId| end_at(body, e, v).and_then(|end| leaving(body, end));
    let (Some(d1), Some(d2)) = (leaves(first), leaves(second)) else {
        return Ok(None);
    };
    Ok((angle(d1, -d2) < tangent).then_some(on_wall))
}

/// The vertices of the edges `picked` (each with its radius) where their side wall has no
/// height, and the turn each picked edge is built in (module docs, the pin's
/// `pinched_wall::plan`); `tangent` the angle (radians) within which two edges run on into
/// each other and two planes are one. `None` where no vertex is planned or the turns cannot
/// be told apart. The convexity of an edge is read at the round's radius ([`character`]).
///
/// # Errors
///
/// A spent budget, a stop, or a convexity read refused.
pub(crate) fn plan(
    body: &Brep,
    picked: &[(EdgeId, f64)],
    tangent: f64,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<PinchedWall>, PlanError> {
    if picked.len() < 2 || !(tangent > 0.0 && tangent < core::f64::consts::FRAC_PI_2) {
        return Ok(None);
    }
    // each vertex of the picked edges, with the picked edges that end there
    let mut at_vertex: Vec<(VertexId, Vec<usize>)> = Vec::new();
    for (i, &(e, _)) in picked.iter().enumerate() {
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        for v in [edge.start().id(), edge.end().id()] {
            match at_vertex.iter_mut().find(|(x, _)| *x == v) {
                Some((_, ends)) => {
                    if !ends.contains(&i) {
                        ends.push(i);
                    }
                }
                None => at_vertex.push((v, vec![i])),
            }
        }
    }
    let mut pinches = Vec::new();
    for (v, ends) in &at_vertex {
        stop.check().map_err(|_| PlanError::Stopped)?;
        let [i, j] = ends[..] else {
            continue;
        };
        let (Some(&(first, ra)), Some(&(second, rb))) = (picked.get(i), picked.get(j)) else {
            continue;
        };
        let Some(on_wall) = pinched_at(body, *v, first, second, tangent, acc, budget, stop)? else {
            continue;
        };
        // the picked edges not concave, and the ridge standing on the wall (its faces' edges
        // with the wall concave)
        let concave = |c: Character| c == Character::Sharp(Bend::Concave);
        let mut ridge = !concave(character(body, first, ra, budget, stop)?)
            && !concave(character(body, second, rb, budget, stop)?);
        for &e in &on_wall {
            if !ridge {
                break;
            }
            ridge = concave(character(body, e, ra.max(rb), budget, stop)?);
        }
        if ridge && let Some(vertex) = body.vertex(*v) {
            pinches.push(Pinch {
                vertex: *v,
                at: vertex.point(),
                edges: [i, j],
            });
        }
    }
    if pinches.is_empty() {
        return Ok(None);
    }
    // the chains: picked edges joined at every vertex that is not planned
    let mut chain_of: Vec<usize> = (0..picked.len()).collect();
    for (v, ends) in &at_vertex {
        if pinches.iter().any(|p| p.vertex == *v) {
            continue;
        }
        let Some(&head) = ends.first() else {
            continue;
        };
        let to = chain_of.get(head).copied().unwrap_or(head);
        for &i in ends {
            let from = chain_of.get(i).copied().unwrap_or(i);
            for c in &mut chain_of {
                if *c == from {
                    *c = to;
                }
            }
        }
    }
    let chain = |i: usize| chain_of.get(i).copied().unwrap_or(i);
    // two turns: the chains coloured over the planned vertices, breadth first
    let mut turn_of_chain: Vec<Option<usize>> = vec![None; picked.len()];
    for start in 0..picked.len() {
        let root = chain(start);
        if turn_of_chain.get(root).copied().flatten().is_some() {
            continue;
        }
        if let Some(slot) = turn_of_chain.get_mut(root) {
            *slot = Some(0);
        }
        let mut queue = vec![root];
        let mut head = 0;
        while let Some(&c) = queue.get(head) {
            head += 1;
            let turn = turn_of_chain.get(c).copied().flatten().unwrap_or(0);
            for p in &pinches {
                let (a, z) = (chain(p.edges[0]), chain(p.edges[1]));
                let next = if a == c {
                    z
                } else if z == c {
                    a
                } else {
                    continue;
                };
                match turn_of_chain.get(next).copied().flatten() {
                    // the chain closes on itself past the vertex: no two turns
                    Some(t) if t == turn => return Ok(None),
                    Some(_) => {}
                    None => {
                        if let Some(slot) = turn_of_chain.get_mut(next) {
                            *slot = Some(1 - turn);
                        }
                        queue.push(next);
                    }
                }
            }
        }
    }
    let turn_of = (0..picked.len())
        .map(|i| turn_of_chain.get(chain(i)).copied().flatten().unwrap_or(0))
        .collect();
    Ok(Some(PinchedWall { pinches, turn_of }))
}

/// What two rounds built in turns through a pinch leave at it, closed (row `PF4911`, scx's
/// own step): each round's end on its ridge face, carried on behind the wall, cuts the wall
/// along the ridge `L`/`T` from `V` up to the rounds' rail on the wall. The first turn's cut
/// is an edge `W`/`L`; the second's runs on that one, an edge `W`/`T` of the same line ending
/// at a vertex of its own on the same point, and the wall keeps a tongue of no width between
/// them. Here the wall's loop goes out along one and back along the other through the vertex
/// at `at`. Each such pair is closed: the two uses leave the wall, the first edge takes the
/// second's place on its ridge face (an edge `L`/`T` again, the ridge carried on), and the
/// second edge and its far vertex merge into the first's. `None` where there is no such
/// pair, or the closed body does not finish, or `look` answers `None`: it is asked before each
/// vertex merged and before each run of a crossing read there.
pub(crate) fn closed_at_pinch(
    body: &Brep,
    at: Point3,
    doc: scx_brep::Document,
    look: &mut impl FnMut() -> Option<()>,
) -> Option<(Brep, scx_brep::Changes)> {
    let tol = body.resolution().approx().mm();
    let near = |p: Point3, q: Point3| (p - q).length() <= tol;
    let pinch = body.vertices().find(|v| near(v.point(), at))?.id();
    // (wall, kept edge, absorbed edge, kept far vertex, absorbed far vertex)
    let mut pairs: Vec<(FaceId, EdgeId, EdgeId, VertexId, VertexId)> = Vec::new();
    for face in body.faces() {
        for lp in face.loops() {
            for u in lp.uses() {
                let w = u.next();
                let (into, out) = (u.edge(), w.edge());
                if into.id() == out.id() || u.end().id() != pinch || w.start().id() != pinch {
                    continue;
                }
                let (va, vb) = (u.start(), w.end());
                if va.id() == vb.id() || !near(va.point(), vb.point()) {
                    continue;
                }
                // the two edges run on one line between those points: their middles meet
                let middle = |e: scx_brep::Edge<'_>| match e.shape() {
                    scx_brep::EdgeShape::Curve { curve, interval } => {
                        Some(curve.point(interval.mid()))
                    }
                    scx_brep::EdgeShape::Collapsed => None,
                };
                let (Some(ma), Some(mb)) = (middle(into), middle(out)) else {
                    continue;
                };
                if !near(ma, mb) || into.fins().len() != 2 || out.fins().len() != 2 {
                    continue;
                }
                pairs.push((face.id(), into.id(), out.id(), va.id(), vb.id()));
            }
        }
    }
    if pairs.is_empty() {
        return None;
    }
    let mut d = body.edit();
    for (wall, ea, eb, va, vb) in pairs {
        let edge_b = body.edge(eb)?;
        let other = edge_b.fins().find(|f| f.face != wall)?;
        // the kept edge in the absorbed one's place on its other face, run the same way
        let b_use = body
            .face(other.face)?
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .find(|u| u.edge().id() == eb)?;
        let from = b_use.start().point();
        let edge_a = body.edge(ea)?;
        let sense = if near(edge_a.start().point(), from) {
            scx_num::frame::Sense::Forward
        } else {
            scx_num::frame::Sense::Reversed
        };
        let geom = b_use.geom().clone();
        d.edit_face(wall, |f| {
            for l in &mut f.loops {
                l.uses.retain(|x| x.edge != ea && x.edge != eb);
            }
        })?;
        d.edit_face(other.face, |f| {
            for l in &mut f.loops {
                for x in &mut l.uses {
                    if x.edge == eb {
                        *x = scx_brep::EdgeUse::new(ea, sense, geom.clone());
                    }
                }
            }
        })?;
        d.write_pcurves(other.face, &doc).ok()?;
        for e in body.vertex(vb)?.edges().map(scx_brep::Edge::id) {
            if e == eb {
                continue;
            }
            let g = d.edge_mut(e)?;
            for end in &mut g.ends {
                if *end == vb {
                    *end = va;
                }
            }
        }
        d.merge_edge(eb, ea)?;
        (d.merge_vertices(&[vb], va, &mut || look().ok_or(())).ok())??;
    }
    let (out, changes) = d.finish(&doc).ok()?;
    Some((out, changes))
}
