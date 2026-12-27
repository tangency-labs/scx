// Written for solidcorex. Apache-2.0.
//! The pin's up-front test for a round ending under a taller wall (row PF4759, the pin's
//! `solidcore_ops::blend::wall_carried_down::round_ending_under_a_wall`, solidcraft#29160):
//! a constant round on edges of a flat face that run tangentially into the foot of a wall
//! standing on that face. The pin reads that event of the geometry before its executives run
//! and, where it holds, builds the round itself (the wall carried down through the round's
//! band) and asks the executives nothing; they would refuse every such round, the next
//! edge's contact line running into the wall's material (`RoundIntoMaterial`). scx builds
//! the same round in its crease trim ([`crate::crease`]'s `turned_end_wall`, row PF3898), so
//! the sampled judgement of an Off chain's rails ([`crate::off_judge`], the pin's executive
//! judgement) must not refuse it as into the material where the pin would not have asked.
//!
//! Ported: the sizes all one radius of a round, the pin's `may_apply` (an edge not picked
//! leaves an end of the picked chain, or the far end of the edge the chain goes on along
//! smoothly there, the way the picked edge does: `chain_of`, `leaves_alongside`,
//! `same_way`, `far_vertex`) and `ground_of` (one plane a face of every picked edge lies on,
//! out of the body the same way, each edge's other face upright on it: `upright`). Not
//! ported (ledger: partial): the rest of the pin's `plan` (`tangent_end`, `runs_under`,
//! `goes_on`), which confirms that the contact line is still under the wall past the edge
//! that touches it. Where `may_apply` and `ground_of` hold and the plan would not, the pin's
//! executives judge the round and refuse it into the material; here the build decides.

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::BlendAsk;

/// How far a direction may lean off what the test asks of it (square or parallel), in the
/// sine of the angle: the pin's `wall_carried_down::LEAN`.
const LEAN: f64 = 1e-4;

/// The pin's floor on the distance under which two points are one in the plan's tests: ten
/// zone tolerances (`plan`'s `tol`; its other term, 1e-7 of the body's diagonal, is not read).
const ZONES: f64 = 10.0;

/// Whether the pin reads the round of `asks` as a round ending under a wall before its
/// executives run (module docs): every ask a round of one radius, and the pin's `may_apply`
/// and `ground_of` hold for their edges. `tol` is the body's resolution.
pub(crate) fn may_hold(body: &Brep, asks: &[BlendAsk], tol: f64) -> bool {
    let Some(first) = asks.first() else {
        return false;
    };
    let crate::Size::Radius(radius) = first.size else {
        return false;
    };
    // a constant round of one size (the pin's `each` all one)
    if asks.iter().any(|a| {
        a.section != scx_surface::blend::Section::Circle
            || !matches!(a.size, crate::Size::Radius(r) if r == radius)
    }) {
        return false;
    }
    let mut picked: Vec<EdgeId> = Vec::new();
    for e in asks.iter().flat_map(|a| a.edges.iter().copied()) {
        if !picked.contains(&e) {
            picked.push(e);
        }
    }
    may_apply(body, &picked) && ground_of(body, &picked, ZONES * tol)
}

/// The pin's `may_apply`: at an end of the picked chain, or at the far end of the edge it goes
/// on along smoothly past one, an edge that is not picked leaves the vertex the way the picked
/// edge (or that edge) does.
fn may_apply(body: &Brep, picked: &[EdgeId]) -> bool {
    for (v, e) in chain_ends(body, picked) {
        if leaves_alongside(body, picked, v, e) {
            return true;
        }
        let Some(back) = crate::runout::leaving(body, e, v) else {
            continue;
        };
        let Some(vertex) = body.vertex(v) else {
            continue;
        };
        for g in vertex.edges() {
            let g = g.id();
            if g == e || picked.contains(&g) {
                continue;
            }
            let Some(along) = crate::runout::leaving(body, g, v) else {
                continue;
            };
            if !same_way(along, -back) {
                continue;
            }
            if let Some(far) = far_vertex(body, g, v)
                && leaves_alongside(body, picked, far, g)
            {
                return true;
            }
        }
    }
    false
}

/// The ends of the picked chain (the pin's `chain_of`): each vertex exactly one picked edge
/// ends at, with that edge, in the order the edges reach them. A closed edge has no end.
fn chain_ends(body: &Brep, picked: &[EdgeId]) -> Vec<(VertexId, EdgeId)> {
    // each vertex: how many picked edges end at it, and the first of them
    let mut counted: Vec<(VertexId, usize, EdgeId)> = Vec::new();
    for &e in picked {
        let Some(edge) = body.edge(e) else {
            return Vec::new();
        };
        let [start, end] = edge.ends();
        if start == end {
            continue;
        }
        for v in [start, end] {
            match counted.iter_mut().find(|(w, _, _)| *w == v) {
                Some((_, count, _)) => *count += 1,
                None => counted.push((v, 1, e)),
            }
        }
    }
    counted
        .into_iter()
        .filter(|&(_, count, _)| count == 1)
        .map(|(v, _, e)| (v, e))
        .collect()
}

/// Whether an edge other than `e`, not picked, leaves `e`'s end vertex `v` the way `e` does
/// (the pin's `leaves_alongside`).
fn leaves_alongside(body: &Brep, picked: &[EdgeId], v: VertexId, e: EdgeId) -> bool {
    let Some(ahead) = crate::runout::leaving(body, e, v) else {
        return false;
    };
    let Some(vertex) = body.vertex(v) else {
        return false;
    };
    vertex.edges().any(|g| {
        let g = g.id();
        g != e
            && !picked.contains(&g)
            && crate::runout::leaving(body, g, v).is_some_and(|along| same_way(along, ahead))
    })
}

/// The other end vertex of edge `e` than `v`; `None` for a closed edge (the pin's
/// `far_vertex`).
fn far_vertex(body: &Brep, e: EdgeId, v: VertexId) -> Option<VertexId> {
    let [s, t] = body.edge(e)?.ends();
    if s == t {
        return None;
    }
    if s == v {
        Some(t)
    } else if t == v {
        Some(s)
    } else {
        None
    }
}

/// Whether the unit directions `a` and `b` are one, to within [`LEAN`] in the sine of the
/// angle between them (the pin's `same_way`).
fn same_way(a: Vec3, b: Vec3) -> bool {
    a.dot(b) > 0.0 && a.cross(b).length() <= LEAN
}

/// The pin's `ground_of`: one plane that a face of every picked edge lies on (within `tol`),
/// out of the body the same way, each edge's other face upright on it.
fn ground_of(body: &Brep, picked: &[EdgeId], tol: f64) -> bool {
    let Some(&e0) = picked.first() else {
        return false;
    };
    'candidates: for f0 in body.edge_faces(e0) {
        let Some((level, _)) = plane_of(body, f0) else {
            continue;
        };
        let Some(up) = crate::runout::outward(body, f0) else {
            continue;
        };
        for &e in picked {
            let faces = body.edge_faces(e);
            let &[first, second] = faces.as_slice() else {
                continue 'candidates;
            };
            let found = [(first, second), (second, first)]
                .into_iter()
                .any(|(top, side)| {
                    plane_of(body, top).is_some_and(|(o, n)| {
                        n.cross(up).length() <= LEAN && (o - level).dot(up).abs() <= tol
                    }) && crate::runout::outward(body, top).is_some_and(|n| n.dot(up) > 0.0)
                        && upright(body, side, up)
                });
            if !found {
                continue 'candidates;
            }
        }
        return true;
    }
    false
}

/// A point of face `f`'s plane and its unit normal; `None` where `f` is not planar.
fn plane_of(body: &Brep, f: FaceId) -> Option<(Point3, Vec3)> {
    match body.face(f)?.surface() {
        Surface::Plane(p) => Some((p.frame().origin(), Vec3::from(p.frame().z()))),
        _ => None,
    }
}

/// Whether face `f` stands upright on a plane square to the unit `up`: a plane holding that
/// direction, or a circular cylinder along it (the pin's `upright`).
fn upright(body: &Brep, f: FaceId, up: Vec3) -> bool {
    match body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Plane(p)) => Vec3::from(p.frame().z()).dot(up).abs() <= LEAN,
        Some(Surface::Cylinder(c)) => Vec3::from(c.frame().z()).cross(up).length() <= LEAN,
        _ => false,
    }
}
