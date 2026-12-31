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
    Brep, FaceId,
    op::{Cx, Done},
};
use scx_num::budget::Exhausted;
use scx_surface::Surface;

use crate::InsertError;

/// Execute `op` between `a` and `b`, injecting verified [`Fact::FaceOnFace`] hints for
/// coplanar planar face pairs (prioritizing `hint_a_faces` on `a`, or all overlapping planar
/// faces when `hint_a_faces` is empty).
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
    let facts = collect_coplanar_face_facts(a, b, hint_a_faces);
    if !facts.facts().is_empty() {
        match boolean_given(a, b, op, &facts, cx) {
            Ok(done) => return Ok(Some(done)),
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
                // Conservative fallback when a candidate coplanar pair had insufficient area overlap.
            }
            Err(_) => return Ok(None),
        }
    }

    match boolean(a, b, op, cx) {
        Ok(done) => Ok(Some(done)),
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
/// overlap with strictly positive 2D area on their bounding boxes.
fn collect_coplanar_face_facts(a: &Brep, b: &Brep, hint_a_faces: &[FaceId]) -> Incidences {
    let res = a.resolution().zone().mm().max(b.resolution().zone().mm());
    let plane_tol = res * 0.05;
    let area_min = res * 8.0;

    let Some(b_box) = b.bounding_box() else {
        return Incidences::NONE;
    };

    // Collect planar faces of `b` with their plane equations and AABBs.
    let mut b_planes = Vec::new();
    for fb in b.faces() {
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
    if b_planes.is_empty() {
        return Incidences::NONE;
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

    let mut facts = Vec::new();
    for fa_id in a_ids {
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

        for &(fb_id, ob, nb, bmin, bmax) in &b_planes {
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
            }
        }
    }

    facts.into_iter().collect()
}
