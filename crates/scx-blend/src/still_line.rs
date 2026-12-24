// Written for solidcorex. Apache-2.0.
//! Asked edges that are straight NURBS lines slowing to a stop at an end, written as the line
//! they are by an even parameter before the blend (row `PF1211`).
//!
//! **What.** A NURBS edge whose first or last control point is repeated has no first
//! derivative at that end (`C'(t) = 0`): it runs on along its line, but only its second
//! derivative says where. The blend's spine is the edge by its own parameter, and both the
//! station's plane row `(v - C).C'` and the march's steps in `t` degenerate there: the plane
//! row loses its rank, the box test over a span reaching the end sees `C'` run from zero to
//! its full length and contracts only on spans far shorter than their distance from the end,
//! and past the end the end piece's polynomial turns back along the line (`C(t0 - h) =
//! C(t0 + h)` for a doubled point), so the stations' planes fold. The pin's blend reads the
//! limiting direction there (SMLib's `Evaluate` with nonzero tangents) and samples its march.
//!
//! **How.** Where the curve is straight, the spine is reparametrised up front: an edge whose
//! control points lie on the line through its ends and run along it one way
//! ([`Curve::line_within`] at no distance, positive weights) is the segment between its ends,
//! point for point. It is written as the degree 1 NURBS line through those ends over the same
//! interval, which [`Curve::as_line`] reads as a line by that parameter, and its pcurves on its
//! faces are written again exact; nothing else of the body changes, and every id is kept. The
//! decision reads the edge alone: the derivative at an end of its interval exactly zero and
//! the control points on the line. A curved edge with no speed at an end is not this step's
//! (its march is a later row).
//!
//! **When not.** An edge whose new pcurves the exact writer cannot give on one of its faces
//! is left as it is (the blend then refuses at its trace, as without this step). Nothing else
//! falls back.

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use crate::insert::InsertError;
use crate::plan::BlendAsk;
use crate::pole_fault::unfinished;

/// The degree 1 NURBS line `edge` is, by its own interval, where it is a straight NURBS edge
/// with no first derivative at an end of it ([module](self)); `None` for any other edge.
fn even_line(body: &Brep, edge: EdgeId) -> Option<(Curve, Vec<FaceId>)> {
    let e = body.edge(edge)?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let Curve::Nurbs(_) = curve else {
        return None;
    };
    let [ta, tb] = [interval.min(), interval.max()];
    let still = |t: f64, side| curve.jet::<1>(t, side).d[0] == Vec3::ZERO;
    if !(still(ta, Approach::Above) || still(tb, Approach::Below)) {
        return None;
    }
    curve.line_within(*interval, 0.0)?;
    let ends = [curve.point(ta), curve.point(tb)].map(|p| [p.x, p.y, p.z]);
    let knots = KnotVector::new(1, vec![ta, ta, tb, tb]).ok()?;
    let line = NurbsCurve::new(knots, ends.to_vec(), None).ok()?;
    let faces = body
        .faces()
        .filter(|f| {
            f.record()
                .loops
                .iter()
                .any(|l| l.uses.iter().any(|u| u.edge == edge))
        })
        .map(scx_brep::Face::id)
        .collect();
    Some((Curve::Nurbs(Arc::new(line)), faces))
}

/// `body` with each asked edge that is a straight NURBS line with no speed at an end written
/// as that line by an even parameter, and its faces' pcurves of it written again exact
/// ([module](self)). `None` where no asked edge is one, or where an exact pcurve of the line
/// is refused on one of its faces (the body is then blended as given).
///
/// # Errors
///
/// [`InsertError::Finish`] where the draft does not finish.
pub(crate) fn straightened(
    body: &Brep,
    asks: &[BlendAsk],
    doc: Document,
) -> Result<Option<Brep>, InsertError> {
    let picks: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let lines: Vec<(EdgeId, Curve, Vec<FaceId>)> = picks
        .into_iter()
        .filter_map(|e| even_line(body, e).map(|(c, f)| (e, c, f)))
        .collect();
    if lines.is_empty() {
        return Ok(None);
    }
    let faces: BTreeSet<FaceId> = lines
        .iter()
        .flat_map(|(_, _, f)| f.iter().copied())
        .collect();
    let mut draft = body.edit();
    // each face's other uses as they are, resolved before the edges change
    let Some(mut kept) = faces
        .iter()
        .map(|&f| draft.kept_uses(f, &doc).map(|k| (f, k)))
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(None);
    };
    for (e, line, _) in &lines {
        let Some(geom) = draft.edge_mut(*e) else {
            return Ok(None);
        };
        let EdgeShape::Curve { interval, .. } = geom.shape else {
            return Ok(None);
        };
        geom.shape = EdgeShape::Curve {
            interval,
            curve: line.clone(),
        };
    }
    for (f, k) in &mut kept {
        for (e, _, _) in &lines {
            drop(k.take(*e));
        }
        let Some(view) = draft.face(*f) else {
            return Ok(None);
        };
        let surface = view.surface().clone();
        let loops: Vec<Vec<_>> = view
            .record()
            .loops
            .iter()
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        // the exact writer's refusal leaves the body as given (module docs)
        let Ok(written) = draft.exact_loops_kept(&surface, &loops, &doc, k) else {
            return Ok(None);
        };
        let edited = draft.edit_face(*f, |rec| {
            for (l, w) in rec.loops.iter_mut().zip(written) {
                for (u, w) in l.uses.iter_mut().zip(w.uses) {
                    u.geom = w.geom;
                    u.bound = w.bound;
                }
            }
        });
        if edited.is_none() {
            return Ok(None);
        }
    }
    let (straight, _) = draft.finish(&doc).map_err(unfinished(doc.resolution()))?;
    Ok(Some(straight))
}
