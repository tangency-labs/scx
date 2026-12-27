// Written for solidcorex. Apache-2.0.
//! A face beside a blended edge that closes to a point at a vertex (row `NG8`; the pin's
//! `fillet_corner::p3::face_closes_to_a_point` and the session's `narrowing_vertex`, #16404,
//! #1390): the cause [`InsertError::FaceClosesToPoint`] names for a corner the blend refuses.
//!
//! At a vertex `v` of an asked edge `a`, a face `F` whose loop leaves `v` along `a` and along
//! another edge `b` with one tangent, in the same sense, has no width between them near `v`:
//! its corner angle there is zero. The blend's contact line on `F` lies off `a` inside `F`,
//! so near `v` it would have to cross `b`:
//!
//! - where `b` is not blended and of the other convexity (a boss's concave base circle
//!   tangent to the convex rim of the face it stands on), past `b` the blend would roll on the
//!   far side of the faces, which it cannot reach, as a tangent chain does not run on into an
//!   edge of the other convexity;
//! - where `b` is blended too and of the same convexity (a hole's rim running on tangentially
//!   into the bottom edge the hole wall touches, #1390), each blend's contact line on `F` is
//!   set back from its own edge, and `F` has no width for either near `v`.
//!
//! Not this case: `b` of the same convexity and not blended (the blend may run over it); `b`
//! with no convexity (its faces tangent); `a` and `b` of two convexities both blended (the
//! mixed corner, refused or built by its own route,
//! [`crate::corner::CornerRoute::RailsCross`]); edges that run on into each other (opposite
//! senses).
//!
//! As in the pin, the closing face does not refuse anything by itself: blends whose round
//! runs out or vanishes at such a vertex build (a round ending on a side a hair inside its
//! cylinder's tangent plane, a shoulder between tangent walls, the fin top rounds that roll
//! over their root rounds), so read before the blend it would refuse what builds. It names
//! the cause of a corner the blend refuses at that vertex ([`InsertError::Corner`]), which
//! otherwise gives only the corner's kind: the pin's `narrowed`, which gives a failure with no
//! reason of its own as the face that closes. The pin reads the cusp within the blend's
//! tangency tolerance (10 degrees by default); here it is exact, tangent to the curves'
//! rounding ([`crate::chain::touch`]), as only a face of no width leaves no room for a blend
//! of any size.
//!
//! Work, only on that refusal: the edges sharing a face with an asked edge at the vertex, each
//! read for its tangent there; an edge's convexity only where a cusp is found.

use scx_brep::{Brep, EdgeId, VertexId};
use scx_num::budget::{Budget, Stop};

use crate::insert::InsertError;
use crate::plan::{Bend, Character, character};
use crate::{BlendAsk, PlanError};

/// `refused` named as the face that closes to a point at its vertex, where it is a corner
/// refusal ([`InsertError::Corner`]) at a vertex of `body` where a face beside an asked edge
/// closes (module docs); otherwise `refused` as it is.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(crate) fn named(
    body: &Brep,
    asks: &[BlendAsk],
    refused: InsertError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<InsertError, InsertError> {
    let InsertError::Corner { vertex, .. } = refused else {
        return Ok(refused);
    };
    Ok(if closes_at(body, asks, vertex, budget, stop)? {
        InsertError::FaceClosesToPoint { vertex }
    } else {
        refused
    })
}

/// Whether a face beside an asked edge closes to a point at `v` (module docs).
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(crate) fn closes_at(
    body: &Brep,
    asks: &[BlendAsk],
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(false);
    };
    let at: Vec<EdgeId> = vertex.edges().map(scx_brep::Edge::id).collect();
    let size_of = |e: EdgeId| {
        asks.iter()
            .find(|a| a.edges.contains(&e))
            .map(|a| a.size.scale().mm())
    };
    // an edge whose convexity does not read is left as it is
    let mut bend = |e: EdgeId, size: f64| -> Result<Option<Bend>, InsertError> {
        match character(body, e, size, budget, stop) {
            Ok(Character::Sharp(bend)) => Ok(Some(bend)),
            Err(PlanError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
            Err(PlanError::Stopped) => Err(InsertError::Stopped),
            Ok(Character::Smooth) | Err(_) => Ok(None),
        }
    };
    for &a in &at {
        let Some(own) = size_of(a) else {
            continue;
        };
        let faces_a = body.edge_faces(a);
        for &b in &at {
            if b == a
                || !body.edge_faces(b).iter().any(|f| faces_a.contains(f))
                || !cusp(body, a, b, v)
            {
                continue;
            }
            let closes = match size_of(b) {
                // both blended: of one convexity
                Some(other) => {
                    let ba = bend(a, own)?;
                    ba.is_some() && ba == bend(b, other)?
                }
                // not blended: sharp and of the other convexity
                None => matches!((bend(a, own)?, bend(b, own)?), (Some(x), Some(y)) if x != y),
            };
            if closes {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether `a` and `b` leave `v` along one tangent in the same sense: parallel to the
/// curves' rounding ([`crate::chain::touch`]) and pointing the same way.
fn cusp(body: &Brep, a: EdgeId, b: EdgeId, v: VertexId) -> bool {
    if !crate::chain::touch(body, a, b, v).unwrap_or(false) {
        return false;
    }
    match (
        crate::runout::leaving(body, a, v),
        crate::runout::leaving(body, b, v),
    ) {
        (Some(ta), Some(tb)) => ta.dot(tb) > 0.0,
        _ => false,
    }
}

#[cfg(test)]
mod tests;
