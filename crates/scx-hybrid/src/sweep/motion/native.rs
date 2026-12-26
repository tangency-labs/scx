// Written for solidcorex. Apache-2.0.
//! Exterior evidence belongs to one ball over its own continuous path.

use super::{
    Aabb, BallPath, BallSweep, BrepSolid, Budget, Check, Error, Outcome, Reason, Report, Stop,
    charge, completed,
};
use crate::NativeSolid;

enum Anchor {
    Missing,
    // An earlier boundary-free placement worth classifying only if no
    // exterior point is found anywhere along this ball's trajectory.
    Candidate { at: f64, inner: BallSweep },
    Exterior,
}

fn point(ball: BallSweep) -> Aabb {
    let p = ball.from.to_array();
    Aabb { min: p, max: p }
}

// For a regular closed solid, signed distance strictly below the
// contracted radius puts interior material inside that ball. This
// includes a centre on the boundary and some exterior centres. Only
// a strictly negative upper bound proves the centre itself is inside.
fn refine(
    solid: &BrepSolid,
    safe_boxes: &mut Option<bool>,
    inner: BallSweep,
    reason: Reason,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Check, Error> {
    // The snapshot is immutable. Verify it once, on first use.
    if safe_boxes.is_none() {
        *safe_boxes = Some(super::super::boxes_covered(solid, budget, stop)?);
    }
    if *safe_boxes != Some(true) {
        return Ok(Check::Pending(reason));
    }
    match solid.distance_bounds_at(inner.from, budget, stop) {
        Ok(d) if d.hi < inner.radius => Ok(Check::Hit((d.hi < 0.).then(|| point(inner)))),
        // The candidate's enclosing ball was already proved boundary-free.
        Ok(d) if reason == Reason::NoExteriorAnchor && d.lo > 0. => Ok(Check::Clear),
        Ok(_) | Err(Error::Unknown | Error::Unsupported) => Ok(Check::Pending(reason)),
        Err(e) => Err(e),
    }
}

impl BallPath<'_> {
    /// Check a validated bounded solid in the part frame. Exclude every
    /// trimmed face throughout the path. Each ball needs an exterior anchor
    /// for its own trajectory. An enclosing ball reaching outside the
    /// body's box or a positive signed-distance bound at its centre
    /// supplies one once all boundary faces are excluded. A lower bound
    /// exceeding the enclosing radius already excludes the entire ball.
    ///
    /// On failure to exclude a face, ask [`BrepSolid::distance_bounds_at`]
    /// at the nominal midpoint centre if the contracted ball has positive
    /// radius. A strict upper bound below that radius proves overlap even
    /// when the centre is outside material. Also try one such query for
    /// each otherwise clear ball still lacking an anchor at the end.
    /// Before the first refinement, verify all face boxes once. This costs
    /// one unit per face and per use of a spline, spherical or procedural
    /// face. A possibly clipped box disables refinement. The same budget
    /// pays for enclosures, face boxes and any point classification.
    /// Cancellation or exhaustion aborts the query.
    pub fn against_brep(
        &self,
        solid: &BrepSolid,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Report, Error> {
        let bounds = solid.spatial_bounds();
        let mut anchors = Vec::new();
        let mut safe_boxes = None;
        let mut report = self.check(budget, stop, |i, at, placement, budget| {
            if i == anchors.len() {
                anchors.push(Anchor::Missing);
            }
            let anchor = anchors.get_mut(i).ok_or(Error::Defect)?;
            let mut outside = super::super::outside(placement.outer.from, bounds);
            if !outside {
                let cell = point(placement.outer);
                match solid.distance_range_with(cell, budget, stop) {
                    Ok(d) if d.lo > placement.outer.radius => {
                        *anchor = Anchor::Exterior;
                        return Ok(Check::Clear);
                    }
                    Ok(d) if d.hi < 0. && placement.inner.is_some() => {
                        return Ok(Check::Hit(Some(cell)));
                    }
                    Ok(d) => outside = d.lo > 0.,
                    Err(Error::Unknown | Error::Unsupported) => (),
                    Err(e) => return Err(e),
                }
            }
            if let Some(id) = placement.outer.boundary_candidate(solid, budget, stop)? {
                let reason = Reason::Boundary(id);
                return match placement.inner {
                    Some(inner) => refine(solid, &mut safe_boxes, inner, reason, budget, stop),
                    None => Ok(Check::Pending(reason)),
                };
            }
            // An enclosing ball disjoint from the boundary connects
            // any exterior point in it to the true ball at this pose.
            if outside || placement.reaches_exterior(bounds) {
                *anchor = Anchor::Exterior;
            } else if matches!(anchor, Anchor::Missing)
                && let Some(inner) = placement.inner
            {
                *anchor = Anchor::Candidate { at, inner };
            }
            Ok(Check::Clear)
        })?;
        if report.outcome == Outcome::Separated {
            for (ball, anchor) in anchors.into_iter().enumerate() {
                charge(budget, stop, 1)?;
                let reason = Reason::NoExteriorAnchor;
                match anchor {
                    Anchor::Exterior => continue,
                    Anchor::Candidate { at, inner } => {
                        match refine(solid, &mut safe_boxes, inner, reason, budget, stop)? {
                            Check::Hit(witness) => {
                                report.outcome = Outcome::Overlap { ball, at, witness };
                                break;
                            }
                            Check::Clear => continue,
                            Check::Pending(_) => (),
                        }
                    }
                    Anchor::Missing => (),
                }
                if report.outcome == Outcome::Separated {
                    report.outcome = Outcome::Unresolved {
                        ball,
                        span: self.domain,
                        reason,
                    };
                }
            }
        }
        completed(Ok(report), stop)
    }
}
