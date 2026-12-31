// Written for solidcorex. Apache-2.0.
//! Accelerated boolean wrapper for Tier-3 solid-tool operations.
//!
//! Translates geometric knowledge already established during Tier-3's spatial planning and
//! analytic tool construction (coplanar support/spandrel faces) into checked
//! [`scx_boolean::Fact`] hints for [`scx_boolean::boolean_given`], letting Stage 2 and
//! Stage 4 skip curve-surface root isolation via 1-unit closed-form bounds. Any refused fact
//! falls back transparently to plain [`scx_boolean::boolean`] for zero-regression soundness.

use std::collections::BTreeSet;

use scx_boolean::{
    BooleanError, BooleanOp, BooleanRefusal, BooleanUnsupported, Fact, Incidences, NoItems,
    boolean, boolean_given,
};
use scx_brep::{
    Brep, EdgeId, EdgeShape, FaceId, Operand,
    op::{Cx, Done},
};
use scx_curve::Curve;
use scx_num::budget::Exhausted;
use scx_surface::Surface;

use crate::InsertError;

/// Execute `op` between `a` and `b`, injecting verified [`Fact::FaceOnFace`] and
/// [`Fact::EdgeOnFace`] hints for coplanar planar face pairs and tool rail edges lying on planar
/// faces of `a` (prioritizing `hint_a_faces` on `a`, or all overlapping planar faces when
/// `hint_a_faces` is empty).
///
/// Returns `Ok(None)` when the boolean itself declines on non-fatal geometry, while propagating
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
///
/// # Errors
///
/// Propagates [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(crate) fn boolean_with_facts(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    hint_a_faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<NoItems>>, InsertError> {
    let mut budget = cx.budget();
    let facts = collect_verified_facts(a, b, hint_a_faces, &mut budget, cx.stop)?;
    let fact_work = budget.used();
    cx.scratch.note_charged(fact_work);
    if !facts.facts().is_empty() {
        match boolean_given(a, b, op, &facts, cx) {
            Ok(mut done) => {
                done.report.work = done.report.work.saturating_add(fact_work);
                return Ok(Some(done));
            }
            Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
                return Err(InsertError::Exhausted(Exhausted {
                    limit: cx.settings.budget().limit(),
                }));
            }
            Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => {
                return Err(InsertError::Stopped);
            }
            Err(
                BooleanError::Refused(BooleanRefusal::FalseFact { .. })
                | BooleanError::Unsupported(BooleanUnsupported::TangentFact { .. }),
            ) => {
                // Conservative fallback when a candidate coplanar/edge fact did not certify.
            }
            Err(_) => return Ok(None),
        }
    }

    match boolean(a, b, op, cx) {
        Ok(mut done) => {
            done.report.work = done.report.work.saturating_add(fact_work);
            Ok(Some(done))
        }
        Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
            Err(InsertError::Exhausted(Exhausted {
                limit: cx.settings.budget().limit(),
            }))
        }
        Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// Find planar face pairs `(fa, fb)` that lie on the exact same plane within resolution and
/// overlap with strictly positive 2D area on their bounding boxes, plus straight/circular edges
/// of `b` lying strictly on planar faces of `a` (such as analytic cylinder/torus tangent rails)
/// that are not already implied by an emitted [`Fact::FaceOnFace`].
fn collect_verified_facts(
    a: &Brep,
    b: &Brep,
    hint_a_faces: &[FaceId],
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Incidences, InsertError> {
    let res = a.resolution().zone().mm().max(b.resolution().zone().mm());
    let plane_tol = res * 0.05;
    let area_min = res * 8.0;

    let Some(b_box) = b.bounding_box() else {
        return Ok(Incidences::NONE);
    };

    // Collect planar faces of `b` with their plane equations and AABBs.
    let mut b_planes = Vec::new();
    for fb in b.faces() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        if let Surface::Plane(pb) = fb.surface()
            && let Some(bb) = fb.bounding_box()
        {
            b_planes.push((
                fb.id(),
                pb.frame().origin(),
                pb.frame().z().as_vec(),
                bb.min(),
                bb.max(),
            ));
        }
    }

    let a_ids: Vec<FaceId> = if hint_a_faces.is_empty() {
        a.faces_meeting(b_box).map(scx_brep::Face::id).collect()
    } else {
        let mut seen = BTreeSet::new();
        let mut out = Vec::new();
        for &fid in hint_a_faces {
            if seen.insert(fid) {
                out.push(fid);
            }
        }
        out
    };

    let mut a_planes = Vec::new();
    let mut facts = Vec::new();
    let mut face_on_face_pairs: BTreeSet<(FaceId, FaceId)> = BTreeSet::new();

    for fa_id in a_ids {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let Some(fa) = a.face(fa_id) else {
            continue;
        };
        let Surface::Plane(pa) = fa.surface() else {
            continue;
        };
        let Some(ab) = fa.bounding_box() else {
            continue;
        };
        let oa = pa.frame().origin();
        let na = pa.frame().z().as_vec();
        let amin = ab.min();
        let amax = ab.max();
        a_planes.push((fa_id, oa, na, amin, amax));

        for &(fb_id, ob, nb, bmin, bmax) in &b_planes {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            if na.dot(nb).abs() < 1.0 - 1.0e-10 {
                continue;
            }
            if (ob - oa).dot(na).abs() > plane_tol {
                continue;
            }
            // Require positive overlap along at least two coordinate axes so zero-area edge/vertex
            // touches are never claimed as FaceOnFace.
            let ox = amax.x.min(bmax.x) - amin.x.max(bmin.x);
            let oy = amax.y.min(bmax.y) - amin.y.max(bmin.y);
            let oz = amax.z.min(bmax.z) - amin.z.max(bmin.z);
            let positive_axes = usize::from(ox > area_min)
                + usize::from(oy > area_min)
                + usize::from(oz > area_min);
            if positive_axes >= 2 && ox >= -res && oy >= -res && oz >= -res {
                facts.push(Fact::FaceOnFace { a: fa_id, b: fb_id });
                face_on_face_pairs.insert((fa_id, fb_id));
            }
        }
    }

    // Emit verified `EdgeOnFace` for straight/circular edges of operand 1 (`b`) lying strictly on a
    // planar face of operand 0 (`a`), skipping edges already implied by an emitted `FaceOnFace`.
    let op_b = Operand::from_raw(1);
    for eb in b.edges() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let eb_id: EdgeId = eb.id();
        let Some(eb_box) = eb.bounding_box() else {
            continue;
        };
        let eb_min = eb_box.min();
        let eb_max = eb_box.max();
        let incident_b_faces: Vec<FaceId> = eb.fins().map(|f| f.face).collect();

        for &(fa_id, oa, na, amin, amax) in &a_planes {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            // Skip if an incident face of `eb` already has `FaceOnFace` with `fa_id`.
            if incident_b_faces
                .iter()
                .any(|&fb_id| face_on_face_pairs.contains(&(fa_id, fb_id)))
            {
                continue;
            }
            // Require AABB proximity before curve-plane check.
            if eb_max.x < amin.x - res
                || eb_min.x > amax.x + res
                || eb_max.y < amin.y - res
                || eb_min.y > amax.y + res
                || eb_max.z < amin.z - res
                || eb_min.z > amax.z + res
            {
                continue;
            }
            let lies_on_plane = match eb.shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(ln),
                    interval,
                } => {
                    let p0 = ln.point(interval.min());
                    let p1 = ln.point(interval.max());
                    (p0 - oa).dot(na).abs() <= plane_tol && (p1 - oa).dot(na).abs() <= plane_tol
                }
                EdgeShape::Curve {
                    curve: Curve::Circle(circ),
                    ..
                } => {
                    let cz = circ.frame().z().as_vec();
                    cz.dot(na).abs() >= 1.0 - 1.0e-10
                        && (circ.frame().origin() - oa).dot(na).abs() <= plane_tol
                }
                _ => false,
            };
            if lies_on_plane {
                facts.push(Fact::EdgeOnFace {
                    operand: op_b,
                    edge: eb_id,
                    face: fa_id,
                });
            }
        }
    }

    Ok(facts.into_iter().collect())
}
