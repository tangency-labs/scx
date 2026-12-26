// Written for solidcorex. Apache-2.0.
//! Keep the reason a numerical point query stopped separate from the
//! geometric enclosures that still hold when it stops.
use super::{
    Aabb, BrepSolid, Budget, Entity, Error, FaceId, Interval, Length, NativeSolid, Point3, Stop,
};

use scx_brep::{Face, UseGeom};
use scx_curve::{AngleAxis, Curve2, arcs::Arcs};
use scx_num::{
    domain::{ParamDomain, UvDomain},
    eft::two_sum,
    math::HALF_PI,
};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

// The sphere's half-turn parameter increases from 0 to 1 as latitude
// runs from -pi/2 to pi/2. A linear angle takes its extrema at the
// two ends. Keep the residual when rounding lands exactly on a pole.
fn latitude(start: f64, travel: f64) -> bool {
    let (angle, residual) = two_sum(start, travel);
    residual.is_finite()
        && (angle > -HALF_PI || (angle == -HALF_PI && residual >= 0.))
        && (angle < HALF_PI || (angle == HALF_PI && residual <= 0.))
}

fn meridian(trim: &UseGeom) -> Option<bool> {
    let UseGeom::Pcurve {
        curve: Curve2::AngleLine(line),
        interval,
    } = trim
    else {
        return None;
    };
    if line.axis() != AngleAxis::V
        || line.arcs() != Arcs::half()
        || line.offset() != 0.
        || line.rate() != 0.
    {
        return None;
    }
    Some(
        [interval.min(), interval.max()]
            .into_iter()
            .all(|t| latitude(line.start(), line.sense().sign() * t)),
    )
}

fn contained(trim: &UseGeom, domain: UvDomain) -> bool {
    [(ParamAxis::U, domain.u), (ParamAxis::V, domain.v)]
        .into_iter()
        .all(|(axis, range)| {
            // A constant transverse coordinate at an end of a revolution
            // need not pay for the angle line's interval widening.
            if let UseGeom::Pcurve {
                curve: Curve2::AngleLine(line),
                ..
            } = trim
                && line.rate() == 0.
                && matches!(
                    (line.axis(), axis),
                    (AngleAxis::U, ParamAxis::V) | (AngleAxis::V, ParamAxis::U)
                )
            {
                return range.holds(line.other());
            }
            match range {
                ParamDomain::Bounded(span) => {
                    trim.stays(axis, span.min(), true) && trim.stays(axis, span.max(), false)
                }
                ParamDomain::AtLeast { from, .. } => trim.stays(axis, from, true),
                ParamDomain::AtMost { to, .. } => trim.stays(axis, to, false),
                ParamDomain::Periodic { .. } | ParamDomain::Unbounded => true,
            }
        })
}

// A trim may cross a bounded end between the samples used by finish.
// The clipped UV box then misses part of the face. Neither a nearest
// point nor the sign from region classification is reliable there.
pub(super) fn covers_trim(face: Face<'_>) -> bool {
    let support = face.surface();
    if !matches!(support, Surface::Procedural(_) | Surface::Sphere(_)) {
        return true;
    }
    let domain = support.domain();
    face.uses().all(|u| {
        if matches!(support, Surface::Sphere(_))
            && let Some(inside) = meridian(u.geom())
        {
            return inside;
        }
        contained(u.geom(), domain)
    })
}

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
    fn require_report_domains(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Error> {
        if !self.point_domains_proved() {
            super::point(p.to_array())?;
            scx_field::charge(budget, stop, 1)?;
            return Err(Error::Unsupported);
        }
        Ok(())
    }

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
    /// Cancellation and exhaustion discard the report. An unproved
    /// sphere trim domain costs one unit and returns
    /// [`Error::Unsupported`] before attempting a numerical result.
    pub fn distance_report_at(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<DistanceReport, Error> {
        self.require_report_domains(p, budget, stop)?;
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
    /// An unproved sphere trim domain costs one unit and
    /// returns [`Error::Unsupported`].
    pub fn distance_bounds_at(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Interval, Error> {
        super::point(p.to_array())?;
        self.require_report_domains(p, budget, stop)?;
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
                    super::index::tighten(b, p, &mut lower, &mut upper);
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn angular_rounding_must_not_hide_pole_overrun() {
        let step = f64::EPSILON / 4.;
        for sign in [-1., 1.] {
            let pole = sign * HALF_PI;
            assert_eq!(pole + sign * step, pole);
            assert!(!latitude(pole, sign * step));
            assert!(latitude(pole, -sign * step));
            assert!(latitude(pole, 0.));
        }
    }
}
