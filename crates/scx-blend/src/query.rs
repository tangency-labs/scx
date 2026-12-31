// Written for solidcorex. Apache-2.0.
//! Reads of a body a blend is asked on (row `BL18`): `&Brep` in, no copy, nothing kept.
//!
//! [`edge_faces_along`] tells which of an edge's two faces a direction points out of, the
//! face a one-sided chamfer measures along when the caller gives a direction instead of a
//! face, and [`wedge_faces_along`] the same of one wedge of an edge that more than two share.
//!
//! [`sides_kept_along_chains`] keeps that choice on one side along a tangent chain of edges
//! (the pin's `chamfer_side::sides_kept_along_chains`, #24995), so a chamfer's sizes never
//! change sides where one of its edges runs on into the next.

use std::collections::BTreeMap;

use scx_bodyq::{Turn, turn_at};
use scx_brep::{Brep, EdgeId, FaceId, FaceSide, Fin, UseGeom, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use crate::TraceError;
use crate::chain::{curve_of, read};

/// The two faces of `edge`, each with its outward unit normal at the edge's middle dotted
/// with `dir`: the larger number is the face `dir` points out of more. The faces are in the
/// pin's order ([`outward`]): first the face whose loop, seen from outside, runs against the
/// edge. A caller breaking a tie by the first face then picks the face the pin picks. The
/// work is two foot inversions.
///
/// # Errors
///
/// [`TraceError::NoEdge`], [`TraceError::Collapsed`] and [`TraceError::NotTwoFaces`] for an
/// edge with no curve or not between two faces, [`TraceError::NoFoot`] where a face's
/// normal is not found, [`TraceError::Exhausted`] and [`TraceError::Stopped`].
pub fn edge_faces_along(
    body: &Brep,
    edge: EdgeId,
    dir: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[(FaceId, f64); 2], TraceError> {
    Ok(outward(body, edge, budget, stop)?.map(|(face, n)| (face, n.dot(dir))))
}

/// [`edge_faces_along`] for one wedge of an edge that more than two faces share: the faces of its two
/// `uses` ([`crate::Wedge::uses`], in either order), each with its outward unit normal at the edge's
/// middle dotted with `dir`, in the same order. Of an edge of two faces its two uses give what
/// [`edge_faces_along`] gives. It does not ask whether the uses bound a wedge: the blend does. The
/// work is a walk over the edge's uses and those of the two faces, and two normals.
///
/// # Errors
///
/// [`TraceError::NoEdge`], [`TraceError::Collapsed`], [`TraceError::NotTwoFaces`] where the uses are not
/// two of the edge's, [`TraceError::NoFoot`] where a face's normal is not found,
/// [`TraceError::Exhausted`] and [`TraceError::Stopped`].
pub fn wedge_faces_along(
    body: &Brep,
    edge: EdgeId,
    uses: [Fin; 2],
    dir: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[(FaceId, f64); 2], TraceError> {
    let (_, [a, b]) = curve_of(body, edge)?;
    let mid = 0.5 * (a + b);
    let e = body.edge(edge).ok_or(TraceError::NoEdge { edge })?;
    stop.check()?;
    budget.charge(2 + e.fins().len() as u64)?;
    let not_two = TraceError::NotTwoFaces { edge };
    if uses[0] == uses[1] || !uses.iter().all(|u| e.fins().any(|f| f == *u)) {
        return Err(not_two);
    }
    // a use is found among its face's loops
    for (i, u) in uses.iter().enumerate() {
        if i == 0 || u.face != uses[0].face {
            let face = body.face(u.face).ok_or(not_two)?;
            crate::picked_wedge::uses_paid::<TraceError>(face, budget, stop)?;
        }
    }
    // the outward normal, and whether the use, seen from outside, runs against the edge
    let read = |fin: Fin| -> Result<(FaceId, f64, bool), TraceError> {
        let on = (e.uses_on(|f| f.id() == fin.face).find(|u| u.fin() == fin)).ok_or(not_two)?;
        let lost = TraceError::NoFoot {
            edge,
            face: fin.face,
        };
        let UseGeom::Pcurve { curve, .. } = on.geom() else {
            return Err(lost);
        };
        let n = (on.face().surface()).normal(curve.point(mid), [Approach::Above; 2]);
        let n = n.ok_or(lost)?.as_vec();
        let inward = on.face().shell(FaceSide::Front).region().is_solid();
        let n = if inward { -n } else { n };
        let runs_with = (fin.sense == Sense::Forward) != inward;
        Ok((fin.face, n.dot(dir), runs_with))
    };
    let [a, b] = [read(uses[0])?, read(uses[1])?];
    let [a, b] = if a.2 && !b.2 { [b, a] } else { [a, b] };
    Ok([(a.0, a.1), (b.0, b.1)])
}

/// The two faces of `edge`, each with its outward unit normal at the edge's middle (the pin's
/// `chamfer_side::outward`), in the pin's `chamfer_side::faces_along` order (row `PF1380`).
/// The first face is the face of the edge's blend edge use (`GetBlendEdgeuse`): its use on
/// the material's side runs with the edge, so its loop seen from outside runs against the
/// edge. A probe of the pin's `edge_faces_along` on a block (every edge, ties along the three
/// axes) puts that face first every time. Where both faces lean alike along a chooser's
/// direction, the first is the one a two-sided chamfer takes its first size on, as in the
/// pin. The work is two foot inversions.
///
/// # Errors
///
/// As [`edge_faces_along`].
pub(crate) fn outward(
    body: &Brep,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[(FaceId, Vec3); 2], TraceError> {
    let (_, [a, b]) = curve_of(body, edge)?;
    let r = read(body, edge, 0.5 * (a + b), budget, stop)?;
    let mut out = [(r.faces[0], r.n[0]), (r.faces[1], r.n[1])];
    let mut runs_with = [false; 2];
    let fins: Vec<_> = body
        .edge(edge)
        .ok_or(TraceError::NoEdge { edge })?
        .fins()
        .collect();
    for (slot, with) in out.iter_mut().zip(&mut runs_with) {
        let face = body.face(slot.0).ok_or(TraceError::NotTwoFaces { edge })?;
        // the natural normal points out of the material where the material is behind it
        let inward = face.shell(FaceSide::Front).region().is_solid();
        if inward {
            slot.1 = -slot.1;
        }
        // the face's use runs with the edge in its natural sense; seen from outside, it
        // runs the other way where the natural normal points into the material
        let fin = fins
            .iter()
            .find(|f| f.face == slot.0)
            .ok_or(TraceError::NotTwoFaces { edge })?;
        *with = (fin.sense == Sense::Forward) != inward;
    }
    // the pin's first face is the one whose loop, seen from outside, runs against the edge
    if runs_with[0] && !runs_with[1] {
        out.swap(0, 1);
    }
    Ok(out)
}

/// The turn (radians) below which [`sides_kept_along_chains`] takes one edge to run on into
/// another at a vertex they share: the pin's `SIDES_CHAIN_TURN`, two degrees.
pub const SIDES_CHAIN_TURN: f64 = core::f64::consts::PI / 90.0;

/// How far apart an edge's two leans must be for [`sides_kept_along_chains`] to let that edge
/// set its chain's side: the pin's `SIDES_LEAN_APART`, far above the rounding of a unit
/// normal, so that the face that leans more is not a rounding's choice.
pub const SIDES_LEAN_APART: f64 = 1e-9;

/// The face each edge's two-sided chamfer takes its first size along, for `leans`: each edge
/// with its two faces and how far each leans along the chooser's direction
/// ([`edge_faces_along`]), kept on one side along every tangent chain the edges make.
///
/// Each edge on its own takes the face that leans more (the first where both lean alike). But
/// where an edge runs on into another (they share a vertex, one turns less than
/// [`SIDES_CHAIN_TURN`] from running straight on into the other there) and they share a face,
/// their chamfers are one chamfer, and its sizes cannot change sides at that vertex: the two
/// bevels would not meet there at any size. So along such a chain the side is set once, by its
/// first edge in `leans` whose leans differ by more than [`SIDES_LEAN_APART`] (its first edge
/// where none does), and carried on from edge to edge: an edge whose faces include the face
/// the previous one takes its first size on takes it on that face too, and one whose faces
/// include the face the previous one takes its second size on takes its first on its other
/// face. A notch cut through a rounded rim: its edge in the top face, on the round and down
/// the side all share the notch's wall, which keeps the second size all along, though on the
/// side both faces are vertical and lean alike (the pin's #24995).
///
/// Edges whose leans tie and that no leaning chain placed then keep one side across every face
/// they share, chain or not: the two upright edges either side of a box's face, both tied along
/// `+z`, take that face's size on both (the pin's #25844). They start from the tied edges a
/// leaning chain did place, nearest first, counted in shared faces: an upright edge beside a
/// notch's rim takes their shared face's size as the rim's upright edges do. A tangent chain of
/// tied edges is placed as one. Where the placed edges next to it disagree, none of them sets it:
/// its edge lowest in the body takes the side it takes alone, and the others follow it.
/// The order of `leans` changes none of this step, from the sides the leaning chains fixed: the
/// first leaning edge of a tangent chain still sets that chain, and tied edges that no placed
/// edge reaches start from the first of them.
///
/// The answer is in the order of `leans`. The work is one turn per pair of edges that share a
/// vertex and a face, each two edge tangents, and two face comparisons at most per pair of tied
/// edges.
///
/// # Errors
///
/// [`TraceError::NoEdge`] for an edge the body does not have.
pub fn sides_kept_along_chains(
    body: &Brep,
    leans: &[(EdgeId, [(FaceId, f64); 2])],
) -> Result<Vec<FaceId>, TraceError> {
    let own: Vec<FaceId> = leans
        .iter()
        .map(|&(_, [(f0, l0), (f1, l1)])| if l1 > l0 { f1 } else { f0 })
        .collect();
    let mut first = own.clone();
    let mut ends: Vec<[VertexId; 2]> = Vec::with_capacity(leans.len());
    for &(e, _) in leans {
        let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
        ends.push([edge.start().id(), edge.end().id()]);
    }
    let apart = |i: &usize| {
        leans
            .get(*i)
            .is_some_and(|&(_, [(_, l0), (_, l1)])| (l1 - l0).abs() > SIDES_LEAN_APART)
    };
    let roots = (0..leans.len())
        .filter(apart)
        .chain((0..leans.len()).filter(|i| !apart(i)));
    let mut set = vec![false; leans.len()];
    // the edge each edge's chain was rooted at
    let mut run: Vec<usize> = (0..leans.len()).collect();
    for root in roots {
        match set.get_mut(root) {
            Some(s) if !*s => *s = true,
            _ => continue,
        }
        let mut queue = vec![root];
        let mut next = 0;
        while let Some(&i) = queue.get(next) {
            next += 1;
            let (Some(&(e, _)), Some(&at)) = (leans.get(i), ends.get(i)) else {
                continue;
            };
            for (j, (&(g, _), other)) in leans.iter().zip(&ends).enumerate() {
                if j == i || set.get(j) != Some(&false) {
                    continue;
                }
                let Some(side) = side_beside(leans, &first, i, j) else {
                    continue;
                };
                if !runs_on(body, e, g, at, *other)? {
                    continue;
                }
                if let (Some(f), Some(s), Some(r)) =
                    (first.get_mut(j), set.get_mut(j), run.get_mut(j))
                {
                    *f = side;
                    *s = true;
                    *r = root;
                }
                queue.push(j);
            }
        }
    }
    // Edges whose leans tie, not placed by a leaning chain, keep one side across any face
    // they share, chain or not: the two upright edges either side of a box's face would else
    // each take their own fins' first face, and so the shared face's size on one and the other
    // size on the other (the pin's #25844). A square corner still carries no side on: only
    // tied edges take part, and a leaning chain's edges are left as it set them.
    //
    // First outward from the tied edges a leaning chain placed, all of them at once, one shared
    // face a round, so that the order of the edges
    // decides nothing on the way out from there.
    let mut held: Vec<bool> = run.iter().map(apart).collect();
    let mut front: Vec<usize> = (0..leans.len())
        .filter(|i| !apart(i) && held.get(*i) == Some(&true))
        .collect();
    while !front.is_empty() {
        // for each chain next to the front: whether an edge there keeps its sides, or turns them
        let mut asked: BTreeMap<usize, [bool; 2]> = BTreeMap::new();
        for (j, (f, r)) in first.iter().zip(&run).enumerate() {
            if held.get(j) != Some(&false) {
                continue;
            }
            for side in front
                .iter()
                .filter_map(|&i| side_beside(leans, &first, i, j))
            {
                let [keep, turn] = asked.entry(*r).or_default();
                *(if side == *f { keep } else { turn }) = true;
            }
        }
        front.clear();
        for (root, [keep, turn]) in asked {
            let members: Vec<usize> = (0..leans.len())
                .filter(|&j| run.get(j) == Some(&root))
                .collect();
            let lowest = members
                .iter()
                .copied()
                .min_by_key(|&j| leans.get(j).map(|&(e, _)| e));
            let turned = if keep && turn {
                lowest.is_some_and(|j| first.get(j) != own.get(j))
            } else {
                turn
            };
            for &j in &members {
                if let (true, Some(f), Some(&(_, pair))) = (turned, first.get_mut(j), leans.get(j))
                {
                    *f = other_face(pair, *f);
                }
                if let Some(h) = held.get_mut(j) {
                    *h = true;
                }
            }
            front.extend(members);
        }
    }
    // then those no placed edge reaches, each group from its first edge in `leans`
    for root in 0..leans.len() {
        match held.get_mut(root) {
            Some(h) if !*h => *h = true,
            _ => continue,
        }
        let mut queue = vec![root];
        let mut next = 0;
        while let Some(&i) = queue.get(next) {
            next += 1;
            for j in 0..leans.len() {
                if held.get(j) != Some(&false) {
                    continue;
                }
                let Some(side) = side_beside(leans, &first, i, j) else {
                    continue;
                };
                if let (Some(f), Some(h)) = (first.get_mut(j), held.get_mut(j)) {
                    *f = side;
                    *h = true;
                }
                queue.push(j);
            }
        }
    }
    Ok(first)
}

/// The face of a pair that is not `f`.
fn other_face([(f0, _), (f1, _)]: [(FaceId, f64); 2], f: FaceId) -> FaceId {
    if f == f0 { f1 } else { f0 }
}

/// The face edge `j` takes its first size on to keep edge `i`'s side across a face they share:
/// the face `i` takes its first on, or the one across from the face `i` takes its second on.
/// `None` where they share no face.
fn side_beside(
    leans: &[(EdgeId, [(FaceId, f64); 2])],
    first: &[FaceId],
    i: usize,
    j: usize,
) -> Option<FaceId> {
    let (&(_, at), &fi, &(_, to)) = (leans.get(i)?, first.get(i)?, leans.get(j)?);
    let second = other_face(at, fi);
    let has = |f: FaceId| to.iter().any(|&(g, _)| g == f);
    if has(fi) {
        Some(fi)
    } else {
        has(second).then(|| other_face(to, second))
    }
}

/// Whether edge `g` (ends `other`) runs on from edge `e` (ends `at`) at a vertex they share,
/// turning less than [`SIDES_CHAIN_TURN`] from straight on there.
fn runs_on(
    body: &Brep,
    e: EdgeId,
    g: EdgeId,
    at: [VertexId; 2],
    other: [VertexId; 2],
) -> Result<bool, TraceError> {
    for v in at {
        if !other.contains(&v) {
            continue;
        }
        match turn_at(body, e, g, v) {
            Ok(Turn::Angle(t)) if t < SIDES_CHAIN_TURN => return Ok(true),
            Ok(_) => {}
            Err(_) => return Err(TraceError::NoEdge { edge: g }),
        }
    }
    Ok(false)
}
