// Written for solidcorex. Apache-2.0.
//! The empty result's witness (PT63; the pin's `Witnesses::of` and `refute`,
//! `solidcore-ops/src/boolean.rs:260-300`).
//!
//! A selection that leaves no material is a correct answer only if no vertex of an operand
//! shows material that should remain. The check is made on an empty result only, so a Boolean
//! with a result pays nothing for it. For a subtraction, a vertex of `a` strictly in a void
//! region of `b` has `a`'s material beside it, outside `b`, so `a - b` is not empty. For an
//! intersection, a vertex of either operand strictly in a solid region of the other has the
//! vertex's own material beside it, inside the other, so the common part is not empty. A
//! union is empty only when both operands are. A vertex on the other operand's boundary
//! decides nothing and is passed over, as are vertices that bound no face, and operands
//! with no solid region (sheets and wires have no side to be on).
//!
//! The pin returns `Error::EmptyRefuted` to the caller. The empty answer here means the
//! pipeline is wrong, not the input, so it is [`BooleanDefect::EmptyRefuted`].

use scx_algo::point_grid::PointGrid;
use scx_bodyq::{BodyqError, PointClass, classify_point_under};
use scx_brep::Brep;
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};

use crate::boolean::BooleanOp;
use crate::error::{BooleanDefect, BooleanError};
use crate::geom::{Operands, recorded};

/// `Ok` when `a op b` may be empty; [`BooleanDefect::EmptyRefuted`] at a vertex that shows
/// material remains.
///
/// `opened`: the empty result records a film it opened ([`scx_brep::op::Removal::Opened`]);
/// the films' own vertices ([`on_film`]) are then passed over.
///
/// Its work is one point classification per vertex of an operand that bounds a face, in
/// `a`'s then `b`'s order, stopping at the first witness; none for a union. With `opened`,
/// before that, a film depth per face at the vertex and face of the other operand.
///
/// # Errors
///
/// [`BooleanDefect::EmptyRefuted`]; [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`]
/// from `budget` and `stop`. Any other failure of a point's classification passes that vertex
/// over, as the pin does.
pub(crate) fn refute_empty(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    opened: bool,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let pairs: &[(&Brep, &Brep, bool)] = match op {
        BooleanOp::Union => &[],
        BooleanOp::Subtract => &[(a, b, false)],
        BooleanOp::Intersect => &[(a, b, true), (b, a, true)],
    };
    for &(from, against, material) in pairs {
        if !from.regions().any(scx_brep::Region::is_solid) {
            continue;
        }
        let ops = Operands {
            a: from,
            b: against,
        };
        // perf: only the vertices about a place are asked how far they are, by the most any two
        // here may stand apart. The grid looks in 27 cubes for each place, so that few are asked
        // all, at less cost and with the same answer.
        let most = |body: &Brep| {
            let all = body.vertices().filter_map(|v| recorded(v.accuracy()));
            all.max_by(|a, b| a.length().mm().total_cmp(&b.length().mm()))
        };
        let near: Vec<_> = against.vertices().collect();
        let grid = (near.len() > 27).then(|| {
            let reach = ops.coincidence(most(against), most(from));
            PointGrid::new(near.iter().map(|x| x.point()), reach)
        });
        for v in from.vertices() {
            if !v.edges().any(|e| e.fins().len() >= 1) {
                continue;
            }
            // A vertex within coincidence of a vertex of the other operand is on its boundary
            // (a stage 2 vertex-vertex contact) and decides nothing: not classified.
            let meets = |x: &scx_brep::Vertex<'_>| {
                x.point().distance(v.point())
                    <= ops.coincidence(recorded(x.accuracy()), recorded(v.accuracy()))
            };
            let on_one = match &grid {
                Some(grid) => grid.near(v.point()).filter_map(|i| near.get(i)).any(meets),
                None => near.iter().any(meets),
            };
            if on_one {
                continue;
            }
            // PF3843: where the result records a film it opened, a vertex of that film (a
            // face at it within the zone of a face of the other operand, on another surface)
            // shows the film's removed material and decides nothing. Any other vertex is
            // asked: a lump the selection lost elsewhere is still refuted.
            if opened && on_film(ops, v) {
                continue;
            }
            match classify_point_under(against, v.point(), proofs, budget, stop) {
                Ok(PointClass::In(r)) => {
                    let solid = against.region(r).is_some_and(scx_brep::Region::is_solid);
                    if solid == material {
                        return Err(BooleanError::Defect(BooleanDefect::EmptyRefuted {
                            at: v.id(),
                        }));
                    }
                }
                Err(BodyqError::Exhausted { limit }) => {
                    return Err(BooleanError::Exhausted { limit });
                }
                Err(BodyqError::Cancelled) => return Err(BooleanError::Cancelled),
                Ok(_) | Err(_) => {}
            }
        }
    }
    Ok(())
}

/// Whether vertex `v` of `ops.a` bounds a face lying within the zone of a face of `ops.b` on
/// another surface ([`crate::guard::pair_depth`]): a vertex of a film the guard may have
/// opened. Faces on the same surface (two bases on one plane) are a contact, not a film.
///
/// Its work: per face at `v`, one film depth per face of `ops.b` on another surface.
fn on_film(ops: Operands<'_>, v: scx_brep::Vertex<'_>) -> bool {
    // perf: on an empty result recording an opened film only, per vertex of an operand, the
    // faces at it each against every face of the other (bounded by the operands' face
    // counts); a nonempty result pays nothing.
    let zone = ops.a.resolution().zone().mm();
    let mut at: Vec<scx_brep::FaceId> = v.edges().flat_map(|e| e.fins().map(|f| f.face)).collect();
    at.sort_unstable();
    at.dedup();
    at.into_iter().any(|fa| {
        let Some(face_a) = ops.a.face(fa) else {
            return false;
        };
        ops.b.faces().any(|face_b| {
            face_b.surface() != face_a.surface()
                && crate::guard::pair_depth(ops, [fa, face_b.id()], None) < zone
        })
    })
}
