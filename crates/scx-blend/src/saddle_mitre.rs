// Written for solidcorex. Apache-2.0.
//! Equal concave chamfers that mitre at a saddle vertex (rows `PF5183`, `PF5184`; ruling D58,
//! 12-17): a vertex of six line edges between planes, three of them concave, at which two or
//! three of the concave edges are chamfered. Beyond the pin, which refuses three and builds
//! two unmitred, their flat ends pinching to the vertex (docs/12
//! `chamfers-meeting-at-a-saddle-vertex-not-mitred`).
//!
//! Each chamfer alone ends there flush on its free cap (row `PF5182`): the plane through the
//! vertex `P` square to its edge, its triangle `P` and the two feet, each side along a convex
//! edge at `P`. Two or three chamfers end so apart, the caps meeting pairwise on the convex
//! edges' pieces from `P` to the shared feet ([`crate::free_cap::apart_caps`]). They then
//! mitre over the empty corner the caps face: the three concave edges' chamfer planes (an
//! unchamfered edge's at the same distance, through the two feet on its supports) meet at one
//! point `M`, and each chamfer's face runs on past its cap up to `M`, over the part of the
//! corner where its own edge's distance back to `P` is the least of the three (the ruling's
//! "each chamfer face carries over the empty octant where its axis coordinate is smallest").
//! What each chamfer adds there is the tetrahedron of `P`, its cap's two feet and `M`; with
//! all three chamfered the tetrahedra fill the corner up to the three planes (15 faces on
//! the three boxes, `V = 50000 + 35 d^2 + d^3/4`); with two, the third edge's tetrahedron is
//! left out, its two faces against the others' (each through `P`, `M` and the unchamfered
//! edge's foot on a chamfered edge's cap) close the corner, and the third edge stays sharp
//! (`d^3/6` over the singles on the three boxes).
//!
//! Built as the blend with every cap flush (the ends apart), then the union of the corner's
//! piece, a polyhedron of those triangles: every face of it a plane, every corner a closed
//! form of the caps' feet. Decided from the geometry before the build ([`piece`]), so the
//! route is the corner's one construction; where the union does not build, the blend is
//! refused at the corner.

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, Entity, FaceId, Origin, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use scx_surface::blend::Section;

use crate::balance::{nested, swept};
use crate::corner::{Cap, solve3_rows};
use crate::flat::Halt;
use crate::insert::{InsertError, MadeFace};
use crate::made_corner::{CornerShape, MadeCorner};
use crate::{CornerKind, Plan};

/// The corner's piece at a saddle vertex: its corners and its triangles, each owned by the
/// chamfered edge whose face it carries on or closes.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Piece {
    /// The vertex the chamfers end at.
    pub(crate) vertex: VertexId,
    /// What the plan named its corner (the refusal's, where the union does not build).
    pub(crate) kind: CornerKind,
    /// `P`, the feet, then `M`.
    pub(crate) corners: Vec<Point3>,
    /// Counter-clockwise seen from outside, with the edge each one belongs to.
    pub(crate) rings: Vec<([usize; 3], EdgeId)>,
}

/// The piece where the chords or chamfers of `caps` (two or three, each ended apart on its free cap at
/// `v`) mitre; `None` where `v` is no saddle vertex of three concave lines and three convex
/// ones whose caps meet on them, or where the planes do not meet beyond the vertex on every
/// edge's side, or another face of the body enters the piece.
pub(crate) fn piece(body: &Brep, plan: &Plan, v: VertexId, caps: &[Cap]) -> Option<Piece> {
    let corner = plan.corner(v)?;
    // chords and chamfers alone: each a plane face (a round's pair keeps its own end, D56)
    let chord = |e: EdgeId| {
        crate::corner::planned_of(plan, e)
            .and_then(crate::Planned::trace)
            .is_some_and(|t| {
                t.runs()
                    .iter()
                    .all(|r| r.blend().section() == Section::Chord)
            })
    };
    if !caps.iter().all(|c| chord(c.edge)) {
        return None;
    }
    let at = body.vertex(v)?.point();
    let tol = body.resolution().approx().mm();
    let n = caps.len();
    if !(2..=3).contains(&n) || corner.blended().len() + corner.others().len() != 6 {
        return None;
    }
    // each edge's direction away from `P`, a line between planes
    let away = |e: EdgeId| -> Option<Vec3> {
        if !crate::corner::plane_round(body, e) {
            return None;
        }
        let g = body.edge(e)?;
        let [s, t] = [g.start().point(), g.end().point()];
        let far = if (s - at).length() > (t - at).length() {
            s
        } else {
            t
        };
        Some((far - at).normalized()?.as_vec())
    };
    // a chamfer's plane: through its two feet, along its edge
    let plane = |feet: [Point3; 2], u: Vec3| -> Option<(Vec3, f64)> {
        let nrm = (feet[1] - feet[0]).cross(u).normalized()?.as_vec();
        Some((nrm, nrm.dot(feet[0] - Point3::ORIGIN)))
    };
    // the feet, shared pairwise by the caps on the convex edges between them; a cap's foot
    // no other cap shares lies on the unchamfered concave edge's support
    let mut feet: Vec<(Point3, EdgeId)> = Vec::new();
    for cap in caps {
        for s in &cap.spokes {
            if !s.along() {
                return None;
            }
            match feet.iter().find(|(_, next)| *next == s.next) {
                Some((p, _)) if (*p - s.foot).length() > tol => return None,
                Some(_) => {}
                None => feet.push((s.foot, s.next)),
            }
        }
    }
    if feet.len() != 3 {
        return None;
    }
    let spoke_edges: Vec<EdgeId> = feet.iter().map(|(_, e)| *e).collect();
    // how many caps rest on each foot: two on a shared one, one on a free one
    let shares: Vec<usize> = spoke_edges
        .iter()
        .map(|e| {
            caps.iter()
                .filter(|c| c.spokes.iter().any(|s| s.next == *e))
                .count()
        })
        .collect();
    let foot_of = |e: EdgeId| feet.iter().position(|(_, g)| *g == e);
    // the chamfered edges' planes, then (two chamfers) the third concave edge's at their
    // free feet
    let mut planes = Vec::with_capacity(3);
    let mut dirs = Vec::with_capacity(3);
    for cap in caps {
        let u = away(cap.edge)?;
        planes.push(plane(cap.spokes.map(|s| s.foot), u)?);
        dirs.push(u);
    }
    if n == 2 {
        let rest: Vec<EdgeId> = corner
            .others()
            .iter()
            .copied()
            .filter(|e| !spoke_edges.contains(e))
            .collect();
        let [x] = rest.as_slice() else {
            return None;
        };
        let u = away(*x)?;
        let free: Vec<Point3> = feet
            .iter()
            .zip(&shares)
            .filter(|&(_, &k)| k == 1)
            .map(|((p, _), _)| *p)
            .collect();
        let [f0, f1] = free.as_slice() else {
            return None;
        };
        planes.push(plane([*f0, *f1], u)?);
        dirs.push(u);
    }
    let [p0, p1, p2] = <[(Vec3, f64); 3]>::try_from(planes).ok()?;
    let m = solve3_rows([p0.0, p1.0, p2.0], Vec3::new(p0.1, p1.1, p2.1))?;
    let m = Point3::ORIGIN + m;
    // the planes meet beyond the vertex on every concave edge's side: past each cap
    if !dirs.iter().all(|u| u.dot(m - at) < -tol) {
        return None;
    }
    // corners: P, the three feet, M
    let mut corners = vec![at];
    corners.extend(feet.iter().map(|(p, _)| *p));
    corners.push(m);
    let mi = corners.len() - 1;
    // per chamfer its tetrahedron (P, its feet, M): its cap and its top; with two, each
    // one's face against the unchamfered edge's tetrahedron
    let mut rings: Vec<([usize; 3], EdgeId)> = Vec::new();
    for cap in caps {
        let [a, b] = cap.spokes.map(|s| foot_of(s.next).map(|i| i + 1));
        let (Some(a), Some(b)) = (a, b) else {
            return None;
        };
        rings.push((outward([0, a, b], mi, &corners)?, cap.edge));
        rings.push((outward([a, b, mi], 0, &corners)?, cap.edge));
        if n == 2 {
            // the foot this cap does not share: its face against the unchamfered edge's
            let lone = if shares.get(a - 1) == Some(&1) { a } else { b };
            let other = if lone == a { b } else { a };
            rings.push((outward([0, lone, mi], other, &corners)?, cap.edge));
        }
    }
    // no other face of the body enters the piece (row `PF5214`): a face whose box meets the
    // piece's box is clear where its slab along its normal (its surface's certified range
    // over its uv box, the normal at the box's middle) leaves every corner of the piece on one
    // side (to within `tol`), so it at most touches the piece's boundary: the far wall through
    // a foot on the rim's corner where the size is the rim's length, a slanted wall beside the
    // piece, whatever kind of surface it is written as. The piece lies in the hull of its
    // corners, so the test is exact on the clear side; a plane's slab has no width.
    let bx = Extent3d::hull(corners.iter().copied())?.expanded(tol)?;
    let mut near: Vec<FaceId> = corner
        .blended()
        .iter()
        .chain(corner.others())
        .filter_map(|&e| body.edge(e))
        .flat_map(|g| g.fins().map(|f| f.face).collect::<Vec<_>>())
        .collect();
    near.sort_unstable();
    near.dedup();
    let clear = |f: &scx_brep::Face<'_>| {
        let Some(nrm) = f
            .uv_box()
            .and_then(|uv| f.surface().normal(uv.mid(), [Approach::Above; 2]))
        else {
            return false;
        };
        let nrm = nrm.as_vec();
        let Some([lo, hi]) = crate::on_edge::span_along(*f, nrm, at) else {
            return false;
        };
        let sides = corners.iter().map(|&c| nrm.dot(c - at));
        let (clo, chi) = sides.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), s| {
            (lo.min(s), hi.max(s))
        });
        clo >= hi - tol || chi <= lo + tol
    };
    if body
        .faces_meeting(bx)
        .any(|f| !near.contains(&f.id()) && !clear(&f))
    {
        return None;
    }
    Some(Piece {
        vertex: v,
        kind: corner.kind(),
        corners,
        rings,
    })
}

/// The caps of the chords or chamfers ended apart at `v` ([`crate::free_cap::apart_caps`])
/// and their mitre's piece, where they mitre ([`piece`]).
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn mitred(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Piece>, Halt> {
    let caps = crate::free_cap::apart_caps(body, plan, v, budget, stop)?;
    Ok(caps.and_then(|caps| piece(body, plan, v, &caps)))
}

/// The triangle `t` ordered counter-clockwise seen from outside its tetrahedron, whose fourth
/// corner is `inner`; `None` where the four are flat.
fn outward(t: [usize; 3], inner: usize, corners: &[Point3]) -> Option<[usize; 3]> {
    let [a, b, c] = t.map(|i| corners.get(i).copied());
    let (Some(a), Some(b), Some(c), Some(i)) = (a, b, c, corners.get(inner).copied()) else {
        return None;
    };
    let nrm = (b - a).cross(c - a);
    let side = nrm.dot(i - a);
    match side.partial_cmp(&0.0)? {
        core::cmp::Ordering::Less => Some(t),
        core::cmp::Ordering::Greater => Some([t[0], t[2], t[1]]),
        core::cmp::Ordering::Equal => None,
    }
}

/// `made`, the blend with its chamfers ended apart at each piece's vertex, with the pieces
/// joined on: the union with each, its new faces made by the chamfered edge each belongs to
/// (the closing faces, and the tops where they stay faces of their own).
///
/// # Errors
///
/// [`InsertError::Corner`] where a piece is not made or its union refused; the stop and the
/// budget.
pub(crate) fn join(
    pieces: &[Piece],
    made: (Brep, Changes, Vec<MadeFace>, Vec<MadeCorner>),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Changes, Vec<MadeFace>, Vec<MadeCorner>), InsertError> {
    let (mut body, mut changes, mut faces, mut corners) = made;
    for piece in pieces {
        cx.stop.check()?;
        // a stop and a spent budget as themselves
        let failed = |kind, cx: &Cx<'_>| {
            if crate::carry_on::stops(kind) {
                crate::carry_on::stopped(kind, cx)
            } else {
                InsertError::Corner {
                    vertex: piece.vertex,
                    kind: piece.kind,
                }
            }
        };
        let rings: Vec<[usize; 3]> = piece.rings.iter().map(|(r, _)| *r).collect();
        let tool = swept(budget, cx, |cx| {
            scx_make::polyhedron(&piece.corners, &rings, cx).map_err(|e| failed(e.kind(), cx))
        })?;
        let done = nested(budget, cx, |cx| {
            boolean(&body, &tool.body, BooleanOp::Union, cx).map_err(|e| failed(e.kind(), cx))
        })?;
        // the made faces carried through the union
        let mut next: Vec<MadeFace> = Vec::with_capacity(faces.len());
        for m in &faces {
            for f in done.changes.faces.kept(m.face) {
                next.push(MadeFace {
                    face: f,
                    ..m.clone()
                });
            }
        }
        // the piece's faces that stay new: made by the edge each belongs to
        for (f, os) in &done.changes.faces.created {
            let owner = os.iter().find_map(|o| match *o {
                Origin::Operand(_, Entity::Face(g)) => tool
                    .faces
                    .faces
                    .iter()
                    .position(|x| *x == g)
                    .and_then(|i| piece.rings.get(i))
                    .map(|(_, e)| *e),
                _ => None,
            });
            if let Some(e) = owner
                && let Some(like) = next.iter().find(|m| m.edge == e).cloned()
                && !next.iter().any(|m| m.face == *f)
            {
                next.push(MadeFace { face: *f, ..like });
            }
        }
        // the chamfers run on over the ends they stopped at
        for c in &mut corners {
            c.carried(&done.changes, &done.body);
            if c.vertex == piece.vertex {
                c.shape = CornerShape::ChamferApex;
            }
        }
        changes = changes.then(done.changes, &done.body, |o| o);
        body = done.body;
        faces = next;
    }
    let changes = crate::carry_on::own(changes, &faces);
    Ok((body, changes, faces, corners))
}
