// Written for solidcorex. Apache-2.0.
//! The underside of a post that hangs over the edge of the face it stands on: a plane face in
//! the plane of that face and facing the other way.
//!
//! With the post's cap and walls deleted and its underside left, two faces of one plane, one
//! looking up and one down, border the gap. No edge can lie between them, so the neighbours do
//! not close it. A deletion takes no face that was not picked, so it is refused and the
//! undersides are named ([`DeleteRefusal::LeavesUnderside`]), as the pin's Delete Face names
//! the faces that are left with nothing to close against (`open_gap_with_faces_to_add`).
//!
//! Only the gap that failed is read: the piece of the deleted faces the refusal names, or the
//! one cycle through the vertex it names, and in it one cycle at a time. A refusal that does not
//! tell which gap it is about stays as it is, and so does one about a gap beside another post's.

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::{Brep, FaceId, FaceSide, VertexId};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::{
    Bound, DeleteRefusal, DeleteUnsupported, Distances, bound_use, bounds, cycles, pieces, planning,
};
use crate::error::{LocalCause, LocalError, LocalRefusal};

/// The plane of plane face `f` and its unit normal out of the material; `None` for another
/// surface or a face with material on both sides or neither.
pub(super) fn outward(body: &Brep, f: FaceId) -> Option<(&Plane, Vec3)> {
    let face = body.face(f)?;
    let Surface::Plane(p) = face.surface() else {
        return None;
    };
    let n = *p.frame().z();
    let solid = |s| face.shell(s).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (true, false) => Some((p, -n)),
        (false, true) => Some((p, n)),
        _ => None,
    }
}

/// Whether `f` and `g` are plane faces of one plane that face opposite ways: all of `f` lies
/// within `tol` of `g`'s plane. Read over `f`'s box in its own plane: from the box's middle,
/// `m` off `g`'s plane, a point `r` away is at most `r` times the sine between the planes
/// farther off. A face with no box is not shown to be one.
pub(super) fn back_to_back(body: &Brep, f: FaceId, g: FaceId, tol: f64) -> bool {
    let (Some((p, n)), Some((q, m))) = (outward(body, f), outward(body, g)) else {
        return false;
    };
    let Some(uv) = body.face(f).and_then(scx_brep::Face::uv_box) else {
        return false;
    };
    let (lo, hi) = (uv.min(), uv.max());
    let middle: Point3 = p.point(Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y)));
    let r = 0.5 * (hi - lo).length();
    let off = (middle - q.frame().origin()).dot(m).abs();
    n.dot(m) < 0.0 && off + r * n.cross(m).length() <= tol
}

/// How the edges the gap cycle `c` runs along on face `f` turn: whether one is proved concave,
/// and whether all are proved convex.
fn turns(
    body: &Brep,
    f: FaceId,
    c: &[Bound],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(bool, bool), LocalError> {
    let (mut concave, mut convex) = (false, true);
    for b in c.iter().filter(|b| b.face == f) {
        let edge = bound_use(body, b)?.edge;
        match convex_along(body, edge, EFF_ZERO_RAD, budget, stop) {
            Ok(ConvexAlong::Convex) => {}
            Ok(turn) => {
                convex = false;
                concave |= turn == ConvexAlong::Concave;
            }
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(BodyqError::Exhausted { limit }) => {
                return Err(CurveError::Exhausted(Exhausted { limit }).into());
            }
            Err(_) => convex = false,
        }
    }
    Ok((concave, convex))
}

/// The neighbours round the gap cycle `c` that are undersides of the deleted faces: back to back
/// with another neighbour round it ([`back_to_back`]) that the deleted faces stand on (an edge
/// of the cycle on it concave), and on the cycle in convex edges alone.
fn undersides(
    body: &Brep,
    c: &[Bound],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, LocalError> {
    let tol = body.resolution().zone().mm();
    let around: BTreeSet<FaceId> = c
        .iter()
        .map(|b| b.face)
        .filter(|&f| outward(body, f).is_some())
        .collect();
    let mut found = Vec::new();
    for &f in &around {
        for &g in around.iter().filter(|&&g| g != f) {
            stop.check().map_err(|_| LocalError::Stopped)?;
            budget.charge(1).map_err(CurveError::Exhausted)?;
            if back_to_back(body, f, g, tol)
                && turns(body, f, c, budget, stop)?.1
                && turns(body, g, c, budget, stop)?.0
            {
                found.push(f);
                break;
            }
        }
    }
    Ok(found)
}

/// What a refusal tells of the gap it is about.
enum Gap<'a> {
    /// The deleted faces it is left by.
    By(&'a [FaceId]),
    /// A vertex on it.
    At(VertexId),
}

/// The cycles of the gap that failed when `gone` was deleted: those of the one piece `gap`
/// names, or the one cycle through its vertex. Empty where it is not told.
fn failed(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    gap: &Gap<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<Bound>>, LocalError> {
    let of = match gap {
        Gap::By(faces) => {
            let faces: BTreeSet<FaceId> = faces.iter().copied().collect();
            let piece = pieces(body, gone)?;
            let at = faces.first().and_then(|f| piece.get(f));
            let whole: BTreeSet<FaceId> = piece
                .iter()
                .filter(|(_, p)| Some(*p) == at)
                .map(|(f, _)| *f)
                .collect();
            if at.is_none() || whole != faces {
                return Ok(Vec::new());
            }
            whole
        }
        Gap::At(_) => gone.clone(),
    };
    let res = body.resolution();
    let work = planning(
        body,
        (res, res.xsect().mm()),
        budget,
        stop,
        Distances::Automatic,
    );
    let mut round = cycles(&bounds(&work, &of)?.0)?;
    if let Gap::At(v) = gap {
        round.retain(|c| c.iter().any(|b| b.from == *v));
        if round.len() != 1 {
            return Ok(Vec::new());
        }
    }
    Ok(round)
}

/// `refused`, the refusal of deleting `faces`, or the one that names their undersides where the
/// gap it is about was refused for its neighbours and some are left round it.
pub(super) fn named(
    body: &Brep,
    faces: &[FaceId],
    refused: LocalError,
    budget: &mut Budget,
    stop: &Stop,
) -> LocalError {
    let gap = match &refused {
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            faces, ..
        }))
        | LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::NeighbourCount {
            faces,
            ..
        })) => Gap::By(faces),
        LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::Junction { vertex })) => {
            Gap::At(*vertex)
        }
        _ => return refused,
    };
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let read = failed(body, &gone, &gap, budget, stop).and_then(|round| {
        let mut found = BTreeSet::new();
        for c in &round {
            found.extend(undersides(body, c, budget, stop)?);
        }
        Ok(found)
    });
    match read {
        Ok(found) if !found.is_empty() => DeleteRefusal::LeavesUnderside {
            faces: found.into_iter().collect(),
        }
        .into(),
        Err(e) if e.spent() || matches!(e, LocalError::Stopped) => e,
        // Nothing found, or a gap this does not read: the deletion's own answer.
        _ => refused,
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    use super::*;

    /// A block 8 high, top at z = 10, with a round post of radius 2 on its side x = 10, 3 high;
    /// what hangs over is cut off below, along the plane through the post's diameter on x = 10,
    /// z = 10 that rises `slope` outward. Gives the body, its top and the post's underside,
    /// whose two vertices are the ends of that diameter.
    fn half_disc(slope: f64) -> (Brep, FaceId, FaceId) {
        let d = Document::default();
        let mut p = PlainCx::new();
        let cx = &mut p.cx(&d);
        let mm = Length::from_mm;
        let up = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let stock = scx_make::block(&up(0.0, -5.0, 2.0), [mm(10.0), mm(10.0), mm(8.0)], cx)
            .unwrap()
            .body;
        let seam_in = Frame::new(Point3::new(10.0, 0.0, 10.0), Vec3::Z, -Vec3::X).unwrap();
        let mut post = scx_make::cylinder(&seam_in, mm(2.0), mm(3.0), cx)
            .unwrap()
            .body;
        if slope > 0.0 {
            // A block under the plane, its top edge along the diameter.
            let out = Vec3::new(1.0, 0.0, slope);
            let under = Frame::new(Point3::new(10.0, -4.0, 10.0), Vec3::Y, out).unwrap();
            assert!(under.y().z < -0.9);
            let tool = scx_make::block(&under, [mm(5.0), mm(5.0), mm(8.0)], cx)
                .unwrap()
                .body;
            post = boolean(&post, &tool, BooleanOp::Subtract, cx).unwrap().body;
        }
        let b = boolean(&stock, &post, BooleanOp::Union, cx).unwrap().body;
        let looks = |down: bool, x: f64| {
            b.faces()
                .map(scx_brep::Face::id)
                .find(|&f| {
                    outward(&b, f).is_some_and(|(_, n)| if down { n.z < -0.5 } else { n.z > 0.5 })
                        && b.face(f).unwrap().uses().all(|u| {
                            let q = u.start().point();
                            (q.z - 10.0).abs() < 1e-9 && q.x < x + 1e-9
                        })
                        && b.face(f)
                            .unwrap()
                            .uses()
                            .any(|u| (u.start().point().x - x).abs() < 1e-9)
                })
                .unwrap()
        };
        let (top, under) = (looks(false, 10.0), looks(true, 10.0));
        (b, top, under)
    }

    /// Both vertices of the underside lie in the top's plane at every slope; only the flat one
    /// lies in it.
    #[test]
    fn a_tilted_half_disc_on_its_diameter_is_not_back_to_back() {
        for (slope, want) in [(0.0, true), (0.3, false), (1e-3, false)] {
            let (b, top, under) = half_disc(slope);
            let ends = |f: FaceId| b.face(f).unwrap().uses().map(|u| u.start().point().z);
            assert!(ends(under).all(|z| (z - 10.0).abs() < 1e-9), "{slope}");
            assert_eq!(back_to_back(&b, under, top, 1e-5), want, "{slope}");
        }
    }
}
