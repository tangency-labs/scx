// Written for solidcorex. Apache-2.0.
//! Keep the reason a numerical point query stopped separate from the
//! geometric enclosures that still hold when it stops.
use super::{
    Aabb, BrepSolid, Budget, Entity, Error, FaceId, Interval, Length, NativeSolid, Point3, Stop,
};

/// What prevented a numerical signed distance in this snapshot.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum DistanceLimit {
    /// Verification stopped at the first face that may still contain a
    /// closer interior point. The range may still settle the sign.
    Nearest {
        /// The unresolved competitor, which need not own the witness.
        face: FaceId,
    },
    /// The numerical minimum was resolved but the region test did not
    /// establish a compatible sign.
    Sign {
        /// The classifier's coincident entity, when it identified one.
        member: Option<Entity>,
    },
    /// A numerical operation failed before a limiting entity was available.
    Numerical,
}

/// Result of a local point query on the registered geometry, in millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum DistanceReport {
    /// Same numerical estimate as [`BrepSolid::distance_at`].
    Value(Length),
    /// The scalar query was inconclusive. The bounds are independent of
    /// the numerical witness and apply only to the stored solid.
    Undecided {
        /// Why the point query stopped.
        limit: DistanceLimit,
        /// Closed interval of signed distance, negative inside. An infinite
        /// endpoint means no finite bound was established on that side.
        range: Interval,
    },
}

pub(super) enum Estimate {
    Value(f64),
    Undecided(DistanceLimit),
}

impl BrepSolid {
    /// As [`Self::distance_at`], retaining a conservative signed range when
    /// the scalar is undecided. A positive lower bound certifies separation
    /// from this body. An interval spanning zero does not establish a sign.
    /// Errors in STEP import, placement and recognition are outside this range.
    ///
    /// Uses the same work as the scalar query on success. Uncertainty adds
    /// one enclosure and, for general solids with face boxes, one unit per
    /// visited tree node or face box and one per vertex use on an
    /// unresolved competing face.
    /// When a nearest competitor still leaves both signs possible, add
    /// one unit and the classification work described in [`Self::distance_bounds_at`].
    /// Cancellation and exhaustion discard the report.
    pub fn distance_report_at(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<DistanceReport, Error> {
        let limit = match self.estimate(p.to_array(), budget, stop) {
            Ok(Estimate::Value(d)) => {
                stop.check().map_err(|_| Error::Cancelled)?;
                return Ok(DistanceReport::Value(Length::from_mm(d)));
            }
            Ok(Estimate::Undecided(limit)) => limit,
            Err(Error::Unknown) => DistanceLimit::Numerical,
            Err(e) => return Err(e),
        };
        let range = self.point_range(p, Some(limit), budget, stop)?;
        Ok(DistanceReport::Undecided { limit, range })
    }

    /// Bound signed distance in local millimetres without first looking for
    /// a numerical minimum. Uses the stored solid, excluding any discrepancy
    /// from STEP recognition and assembly placement.
    ///
    /// Charge one unit for the enclosure and one per visited tree node or
    /// face box on a general body. If the bounds still straddle zero,
    /// charge one more unit plus
    /// the kernel's point classification. Only a definite region cuts the
    /// interval. A point in the coincidence band may retain both signs.
    /// The diagnostic report can additionally use the limiting face's rim
    /// when it knows which competitor stopped the minimum search.
    ///
    /// # Errors
    /// Invalid input, cancellation, exhausted work or kernel failure.
    pub fn distance_bounds_at(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Interval, Error> {
        super::point(p.to_array())?;
        self.point_range(p, None, budget, stop)
    }

    fn point_range(
        &self,
        p: Point3,
        limit: Option<DistanceLimit>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Interval, Error> {
        let xyz = p.to_array();
        let cell = Aabb { min: xyz, max: xyz };
        let mut range = match self.distance_range_with(cell, budget, stop) {
            Ok(range) => range,
            // Even when the Euclidean norm overflows, a separating box
            // halfspace can still give a finite lower bound.
            Err(Error::Unknown) => {
                let gap = self
                    .body
                    .bounding_box()
                    .ok_or(Error::Defect)?
                    .separation_lower(p);
                Interval {
                    lo: if gap > 0. { gap } else { f64::NEG_INFINITY },
                    hi: f64::INFINITY,
                }
            }
            Err(e) => return Err(e),
        };
        let mut lower = 0.;
        if self.primitive.is_none()
            && let Some(boxes) = &self.boxes
        {
            // Every nonempty face box contains at least one boundary point.
            // The smallest farthest radius bounds the magnitude from above.
            // Every boundary point belongs to some box, so the minimum gap
            // bounds the magnitude from below. Only use it with known sign.
            let mut upper = (-range.lo).max(range.hi);
            // The tree adds internal node visits. Use the cheaper linear
            // path for small bodies, even if the inversion uses an index.
            if boxes.len() >= 64
                && let Some(index) = &self.index
            {
                let (lo, hi) = index.magnitude(boxes, p, budget, stop)?;
                lower = lo;
                upper = upper.min(hi);
            } else {
                lower = f64::INFINITY;
                for b in boxes {
                    scx_field::charge(budget, stop, 1)?;
                    let gap = b.separation_lower(p);
                    lower = lower.min(gap);
                    if gap < upper {
                        upper = upper.min(b.radius_upper(p));
                    }
                }
            }
            // A stored rim vertex also belongs to the boundary. Its
            // accuracy-expanded box can be much smaller than a whole face
            // near a trim. Use the actual vertices, never the computed foot.
            if let Some(DistanceLimit::Nearest { face }) = limit {
                for u in self.body.face(face).ok_or(Error::Defect)?.uses() {
                    scx_field::charge(budget, stop, 1)?;
                    if let Some(b) = u.start().bounding_box()
                        && b.separation_lower(p) < upper
                    {
                        upper = upper.min(b.radius_upper(p));
                    }
                }
            }
            range.lo = range.lo.max(-upper);
            range.hi = range.hi.min(upper);
        }
        // The region classifier is independent of the unresolved witness.
        // A Sign report already tried it. Do not retry a numerical failure.
        if range.lo < 0.
            && range.hi > 0.
            && matches!(limit, None | Some(DistanceLimit::Nearest { .. }))
        {
            scx_field::charge(budget, stop, 1)?;
            match scx_bodyq::classify_point(&self.body, p, budget, stop).map_err(super::query_error)
            {
                Ok(scx_bodyq::PointClass::In(id)) => {
                    if self.body.region(id).ok_or(Error::Defect)?.is_solid() {
                        range.hi = 0.;
                    } else {
                        range.lo = 0.;
                    }
                }
                Ok(_) | Err(Error::Unsupported | Error::Unknown) => {}
                Err(e) => return Err(e),
            }
        }
        if range.lo >= 0. {
            range.lo = range.lo.max(lower);
        } else if range.hi <= 0. {
            range.hi = range.hi.min(-lower);
        }
        if range.lo > range.hi {
            return Err(Error::Defect);
        }
        stop.check().map_err(|_| Error::Cancelled)?;
        Ok(range)
    }
}
