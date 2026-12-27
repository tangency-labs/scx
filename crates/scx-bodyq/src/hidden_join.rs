// Written for solidcorex. Apache-2.0.
//! [`hidden_join`]: whether a blend's edge pick passes over an edge, the pin's visibility rule
//! for SolidCraft's blend picks (row PF5574). Not the generic angular query
//! ([`tangent_all_along`](crate::tangent_all_along), [`tangent_sampled`]): an edge only tangent
//! (G1) stays visible.
//!
//! **The pin's rule.** SolidCraft's `blend_smlib::resolve` passes over the edges its solidcore
//! kernel hides from the shaded view: the union of two flags computed apart, as
//! `Body::flag_mesh_edges` keeps them, `topo::seam_flags` (the seams of a curved surface) and
//! `smooth_edges::flags(..).0` (the smooth joins). In order:
//! - a **seam** is hidden (`seam::is_seam`): an edge where one curved face meets
//!   itself (a whole turn of a cylinder), or between two curved faces on one surface with one
//!   outward side within the body's surface tolerance (the pin's `topo::is_seam` with
//!   `cad_geom::surf::Surf::same`). Smoothness and splits do not enter: a curvature jump
//!   inside the tolerance is still a seam, and so is an authored split across a cylinder;
//! - an **authored split** that is no seam (a line Split Face made, which the caller names) is
//!   kept, whatever its faces do (`smooth_edges::classify`: `on_split_line` is sharp);
//! - two faces **not of one kind** (one analytic, one NURBS or procedural) are a feature line,
//!   kept (`smooth_edges::one_kind`);
//! - otherwise the edge is hidden when it is a **smooth join** (G2): its faces tangent within
//!   the angle and bending alike across it ([`join_sampled`]), and so is every edge of its
//!   **whole join**, the edges between the same faces that continue it at a vertex (their
//!   curves' tangents within the angle of one line there; `smooth_edges::whole_joins`), the
//!   authored splits left out. An edge unknown there is kept.
//!
//! **Proof and sample.** The rule's exact parts (seams, splits, kinds) are decided exactly. A
//! join's tangency is proved where both faces can be read ([`proof_reads`]): an edge proved
//! not tangent is kept with no debt. Its curvature agreement is read at stations only (the
//! pin's sampled test; no Prove arm yet, pending), so every verdict that reached the stations
//! owes [`Owed::TangentSampled`].
//!
//! [`tangent_sampled`]: crate::tangent_sampled
//! [`Owed::TangentSampled`]: scx_num::cert::Owed::TangentSampled

use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::{BodyqError, BodyqRefusal};
use crate::seam::is_seam;
use crate::tangent::{Tangency, tangent_all_along};
use crate::tangent_sampled::{join_sampled, proof_reads};

/// A [`hidden_join`] verdict.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Shown {
    /// The pick passes over the edge.
    pub hidden: bool,
    /// [`Owed::TangentSampled`] where the verdict read stations; `None` where it is exact or
    /// proved.
    pub owed: Option<Owed>,
}

/// Whether a blend's edge pick passes over `edge` of `body` (the module docs), at the smooth
/// angle `angle` (radians; SolidCraft's half a degree), keeping the authored splits `splits`.
///
/// # Errors
///
/// Refused for an edge the body does not have or an angle not finite, positive and below pi
/// ([`Tolerance`](BodyqRefusal::Tolerance)); those of [`tangent_all_along`] and
/// [`join_sampled`] on the edge and its whole join; one unit of `budget` for each pair of
/// edges compared at a vertex.
pub fn hidden_join(
    body: &Brep,
    edge: EdgeId,
    angle: f64,
    splits: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Shown, BodyqError> {
    if !(angle.is_finite() && angle > 0.0 && angle < core::f64::consts::PI) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let e = body
        .edge(edge)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(edge),
        }))?;
    let exact = |hidden| Ok(Shown { hidden, owed: None });
    if matches!(e.shape(), EdgeShape::Collapsed) {
        return exact(false);
    }
    let Some([a, b]) = body.edge_face_pair(edge) else {
        return exact(false);
    };
    // the seam flag, apart from smoothness and splits (the pin's `topo::seam_flags`)
    if is_seam(body, [a, b]) {
        return exact(true);
    }
    if splits.contains(&edge) {
        return exact(false);
    }
    let (Some(sa), Some(sb)) = (surface(body, a), surface(body, b)) else {
        return exact(false);
    };
    if analytic(sa) != analytic(sb) {
        return exact(false);
    }
    let mut owed = None;
    let mut hidden = smooth(body, edge, angle, &mut owed, budget, stop)?;
    if hidden {
        for other in whole_join(body, edge, [a, b], angle, splits, budget, stop)? {
            if !smooth(body, other, angle, &mut owed, budget, stop)? {
                hidden = false;
                break;
            }
        }
    }
    Ok(Shown { hidden, owed })
}

fn surface(body: &Brep, f: FaceId) -> Option<&Surface> {
    body.face(f).map(scx_brep::Face::surface)
}

/// One of the analytic kinds (the pin's `one_kind`: plane, cylinder, cone, sphere, torus), not
/// a NURBS or procedural surface.
fn analytic(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
    )
}

/// Is `edge` a smooth join on its own (G2 at the stations), the tangency proved first where
/// the proof reads both faces (the module docs); `owed` set where stations were read.
fn smooth(
    body: &Brep,
    edge: EdgeId,
    angle: f64,
    owed: &mut Option<Owed>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    // the route from the faces, up front: a proof of not tangent settles it
    if proof_reads(body, edge) {
        match tangent_all_along(body, edge, angle, budget, stop) {
            Ok(Tangency::Tangent { .. }) => {}
            Ok(_) | Err(BodyqError::Refused(BodyqRefusal::OneSided { .. })) => return Ok(false),
            Err(e) => return Err(e),
        }
    }
    *owed = Some(Owed::TangentSampled);
    Ok(join_sampled(body, edge, angle, budget, stop)?.is_some_and(|j| j.smooth))
}

/// The other edges of `edge`'s whole join (the module docs): reached from it through vertices,
/// each between the same faces, no authored split, and leaving the shared vertex opposite the
/// edge it continues within `angle`.
fn whole_join(
    body: &Brep,
    edge: EdgeId,
    between: [FaceId; 2],
    angle: f64,
    splits: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EdgeId>, BodyqError> {
    let key = |f: [FaceId; 2]| if f[0] <= f[1] { f } else { [f[1], f[0]] };
    let between = key(between);
    let cos = scx_num::fmath::cos(angle);
    let mut found = vec![edge];
    let mut k = 0;
    while let Some(&at) = found.get(k) {
        k += 1;
        let Some(e) = body.edge(at) else { continue };
        for (end, v) in e.ends().into_iter().enumerate() {
            let Some(out) = leaving(body, at, end) else {
                continue;
            };
            let Some(vertex) = body.vertex(v) else {
                continue;
            };
            for next in vertex.edges() {
                let id = next.id();
                if found.contains(&id)
                    || splits.contains(&id)
                    || body.edge_face_pair(id).map(key) != Some(between)
                {
                    continue;
                }
                stop.check()?;
                budget.charge(1)?;
                let ends = next.ends();
                let continues = (0..2)
                    .filter(|&j| ends.get(j) == Some(&v))
                    .any(|j| leaving(body, id, j).is_some_and(|d| d.dot(out) <= -cos));
                if continues {
                    found.push(id);
                }
            }
        }
    }
    Ok(found.split_off(1))
}

/// The unit tangent of `edge`'s curve leaving its end `end` (0 its start, 1 its end).
fn leaving(body: &Brep, edge: EdgeId, end: usize) -> Option<Vec3> {
    let EdgeShape::Curve { curve, interval } = body.edge(edge)?.shape() else {
        return None;
    };
    let (t, sign, side) = if end == 0 {
        (interval.min(), 1.0, Approach::Above)
    } else {
        (interval.max(), -1.0, Approach::Below)
    };
    let [d] = curve.jet_over::<f64, 1>(t, side).d;
    (d * sign).normalized().map(scx_num::math::UnitVec3::as_vec)
}
