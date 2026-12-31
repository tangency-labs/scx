// Written for solidcorex. Apache-2.0.
//! The end piece of a chain that a curved end face uses up before the turn (issue 3336).
//!
//! A chain ends on a cylinder or a cone that turns away from the edge, and turns a corner near that
//! end. The rail of the end piece runs from the end face to the mitre of the turn. Both move with
//! the size, the end face on along the edge and the mitre back, and from the size on where they meet
//! that rail has no length: the mitre trims it to nothing ([`CornerError::Trim`]). The blend is still
//! there. Its end piece comes to a point on the other rail's side, and the end face ends the next
//! piece too. No loop of rails and ribs closes such a face, so the blend is cut at the creases
//! ([`crate::crease`]), which takes the end face over the turn.
//!
//! The trim lets the two blends meet on their mitre. So only a turn routed as a mitre goes there. A
//! round that rolls about the side edge of an inward turn has another shape, and stays refused.

use scx_brep::{Brep, EdgeId, Vertex, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_surface::Surface;

use crate::corner::CornerError;
use crate::plan::Planned;
use crate::{Bend, CornerEvent, CornerRoute, InsertError, Link, Overflow, Plan, TurnKind};

/// The open end of the convex chain that `refused` names as trimmed to nothing at a turn (module
/// docs), of a plan whose corners are routed (`routes`). `None` for any other refusal, a turn that is
/// no mitre, a chain with a turn at both its ends, and an end on anything but one cylinder or cone.
///
/// **Cost.** A unit a corner, a chain, a link of one, and an edge at the chain's open end.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`], never told as `None`.
pub(crate) fn used_up(
    body: &Brep,
    plan: &Plan,
    routes: &[(VertexId, CornerRoute)],
    refused: &InsertError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Overflow>, InsertError> {
    let &InsertError::CornerSolve {
        vertex: turn,
        cause: CornerError::Trim { edge },
        ..
    } = refused
    else {
        return Ok(None);
    };
    stop.check()?;
    let links = |c: &Planned| c.chain().links().len() + 1;
    budget.charge((plan.chains().iter().map(links).sum::<usize>() + routes.len()) as u64)?;
    let mitre = CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre));
    if !routes.iter().any(|(v, r)| *v == turn && *r == mitre) {
        return Ok(None);
    }
    let ends = |c: &Planned| -> Option<[(EdgeId, VertexId); 2]> {
        let links = c.chain().links();
        let at = |l: &Link, exit: bool| Some((l.end_piece(exit), l.end_vertex(body, exit).ok()?));
        Some([at(links.first()?, false)?, at(links.last()?, true)?])
    };
    let named = |c: &Planned| c.chain().links().iter().any(|l| l.covers(edge));
    let Some((chain, planned)) = plan.chains().iter().enumerate().find(|(_, c)| named(c)) else {
        return Ok(None);
    };
    if planned.bend() != Bend::Convex || planned.chain().is_closed() {
        return Ok(None);
    }
    let (last, vertex) = match ends(planned) {
        Some([(_, a), open] | [open, (_, a)]) if a == turn && open.1 != turn => open,
        _ => return Ok(None),
    };
    // another turn there
    let turned = (plan.chains().iter().enumerate())
        .filter(|(k, _)| *k != chain)
        .filter_map(|(_, c)| ends(c))
        .any(|e| e.iter().any(|(_, v)| *v == vertex));
    if turned {
        return Ok(None);
    }
    let mut own = Vec::new();
    let mut walls = Vec::new();
    for e in body.vertex(vertex).into_iter().flat_map(Vertex::edges) {
        stop.check()?;
        budget.charge(1)?;
        let faces = e.fins().map(|n| n.face);
        if e.id() == last {
            own.extend(faces);
        } else {
            walls.extend(faces);
        }
    }
    walls.retain(|f| !own.contains(f));
    walls.sort_unstable();
    walls.dedup();
    let &[face] = &walls[..] else {
        return Ok(None);
    };
    let curved = body
        .face(face)
        .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Cone(_)));
    Ok(curved.then_some(Overflow::End {
        chain,
        vertex,
        face,
        met: None,
    }))
}
