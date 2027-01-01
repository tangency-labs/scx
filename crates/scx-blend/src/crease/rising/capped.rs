// Written for solidcorex. Apache-2.0.
//! A blend by the rule before the styles ([`crate::EndStyle::AsBefore`]) that is capped square to its edge at the
//! bend of an end wall (#3610).
//!
//! The wall leans out from the edge's end and, above a bend, leans out further. Where its lower part is lower than
//! the blend, [`crate::narrow_end`] caps the blend at the bend, square to the edge (its rule 2). That is neither the
//! lower part's plane, on which [`crate::EndStyle::Square`] stops, nor the wall, up which
//! [`crate::EndStyle::RunOn`] goes, and nothing says so. So the rule before is built there as a run-on.
//!
//! **Only at such a cap.** Where the end may have one is read from its corner ([`bends`]), and the cap is then
//! looked for in the finished blend ([`is_capped`]). An end of the rule before on the first wall's plane, or one that
//! went up the wall already, is as it was. So is one whose wall bends along the edge (a step, row `PF8133`).

use super::{ALONG, unit};
use scx_brep::{Brep, EdgeId, Face, FaceId, VertexId};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

/// A bend of an end wall on a face beside the edge, and the edge's direction out past its end, a unit.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Bend {
    at: Point3,
    out: Vec3,
    /// The lower part of the wall, which ends there.
    pub(crate) wall: FaceId,
}

/// The edges at the vertex `v` with their faces, where the edges are three.
fn corner(body: &Brep, v: VertexId) -> Option<Vec<(EdgeId, Vec<FaceId>)>> {
    let edges = body.vertex(v)?.edges().take(4);
    let found: Vec<_> = edges
        .map(|e| (e.id(), e.fins().take(3).map(|f| f.face).collect()))
        .collect();
    (found.len() == 3).then_some(found)
}

/// Where the face `edge` ends on at `v` goes on past `v` along a face beside the edge, as a wall that leans out
/// does, and comes to an end before a face that may stand across the edge. None at every other end.
// perf: #3610: three edges at each of up to three corners, and the normals of plane faces
pub(crate) fn bends(body: &Brep, edge: EdgeId, v: VertexId, tol: f64) -> Vec<Bend> {
    let read = || {
        let (at, here) = (body.vertex(v)?.point(), corner(body, v)?);
        let out = -unit(crate::runout::leaving(body, edge, v)?)?;
        let own = &here.iter().find(|(e, _)| *e == edge)?.1;
        let past = |(e, sides): &(EdgeId, Vec<FaceId>)| {
            let wall = *sides.iter().find(|f| !own.contains(f))?;
            let far = (body.edge(*e)?.ends()).into_iter().find(|w| *w != v)?;
            let to = body.vertex(far)?.point();
            if *e == edge || !sides.iter().any(|f| own.contains(f)) || (to - at).dot(out) <= tol {
                return None;
            }
            let across =
                |f: &FaceId| crate::runout::outward(body, *f).is_none_or(|n| n.dot(out) > ALONG);
            let there = corner(body, far)?;
            let mut beyond = (there.iter().flat_map(|(_, f)| f)).filter(|f| !sides.contains(f));
            beyond.any(across).then_some(Bend { at: to, out, wall })
        };
        Some(here.iter().filter_map(past).collect())
    };
    read().unwrap_or_default()
}

/// Whether `made`, a blend of `body`, has a flat face square to the edge through one of `bends` that the part does
/// not have. `pay` is asked before each face is read.
///
/// # Errors
///
/// `pay`'s.
pub(crate) fn is_capped<E>(
    bends: &[Bend],
    (body, made): (&Brep, &Brep),
    tol: f64,
    mut pay: impl FnMut() -> Result<(), E>,
) -> Result<bool, E> {
    for f in made.faces() {
        pay()?;
        let flat = |f: Face<'_>| match f.surface() {
            Surface::Plane(p) => bends.iter().any(|b| {
                Vec3::from(p.frame().z()).cross(b.out).length() <= ALONG
                    && (p.frame().origin() - b.at).dot(b.out).abs() <= tol
            }),
            _ => false,
        };
        if flat(f) && !body.face(f.id()).is_some_and(flat) {
            return Ok(true);
        }
    }
    Ok(false)
}
