// Written for solidcorex. Apache-2.0.
//! Keep the reason a numerical point query stopped separate from the
//! geometric enclosures that still hold when it stops.
use super::{
    Aabb, BrepSolid, Budget, Entity, Error, FaceId, Interval, Length, NativeSolid, Point3, Stop,
};

use scx_brep::{EdgeShape, Face, UseGeom};
use scx_curve::Curve2;
use scx_num::{
    domain::{ParamDomain, UvDomain},
    extent2d::Extent2d,
    extent3d::Extent3d,
};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

fn contained(trim: &UseGeom, domain: UvDomain) -> bool {
    // Zero allowance: a proof that nothing passes the end, on parts of the
    // curve where the enclosure of the whole is too wide to tell.
    let stays = |axis, end, above| trim.overrun(axis, end, above, 0.).is_some();
    [(ParamAxis::U, domain.u), (ParamAxis::V, domain.v)]
        .into_iter()
        .all(|(axis, range)| match range {
            ParamDomain::Bounded(span) => {
                stays(axis, span.min(), true) && stays(axis, span.max(), false)
            }
            ParamDomain::AtLeast { from, .. } => stays(axis, from, true),
            ParamDomain::AtMost { to, .. } => stays(axis, to, false),
            ParamDomain::Periodic { .. } | ParamDomain::Unbounded => true,
        })
}

// A tilted sphere can carry a collapsed pole just beyond its chart.
// Do not let a lone seam crossing the pole establish that convention.
// Require the collapsed edge itself at a constant latitude beyond the
// same pole, and prove the image of the entire extra strip fits inside
// the unpadded surface box at every longitude.
fn covered_pole(face: Face<'_>, end: f64, above: bool) -> bool {
    let mut extra = 0_f64;
    let mut collapsed = false;
    for u in face.uses() {
        let trim = u.geom();
        if trim.overrun(ParamAxis::V, end, above, 0.).is_some() {
            continue;
        }
        // Limit the search to a rounding-scale strip. The size of an
        // overrun alone is never a proof of containment.
        let Some(bound) = trim.overrun(ParamAxis::V, end, above, 8. * f64::EPSILON) else {
            return false;
        };
        extra = extra.max(bound);
        if matches!(u.edge().shape(), EdgeShape::Collapsed)
            && let UseGeom::Pcurve {
                curve: Curve2::Line(line),
                ..
            } = trim
            && line.direction().y == 0.
            && (if above {
                line.origin().y < end
            } else {
                line.origin().y > end
            })
        {
            collapsed = true;
        }
    }
    if extra == 0. {
        return true;
    }
    let (lo, hi) = if above {
        (-extra, 0.)
    } else {
        (1., (1. + extra).next_up())
    };
    collapsed
        && Extent2d::from_bounds(0., lo, 1., hi)
            .and_then(|uv| face.surface().box_over(uv))
            .zip(face.surface_box())
            .is_some_and(|(band, original)| band.is_contained_by(&original, 0.))
}

// A trim may cross a bounded end between the samples used by finish.
// The clipped UV box then misses part of the face. Neither a nearest
// point nor the sign from region classification is reliable there.
pub(super) fn covers_trim(face: Face<'_>) -> bool {
    match face.surface() {
        Surface::Sphere(_) => covered_pole(face, 0., true) && covered_pole(face, 1., false),
        Surface::Procedural(_) => {
            let domain = face.surface().domain();
            face.uses().all(|u| contained(u.geom(), domain))
        }
        _ => true,
    }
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
    pub(super) fn require_report_domains(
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
    /// unresolved competing face. A coincident face adds a face inversion
    /// and one unit to enclose the surface at a proved interior parameter.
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

    // Inversion only suggests a parameter. Prove membership against
    // the trims and enclose the surface there, independently of the
    // numerical foot's position, distance and optimality.
    fn coincident_radius(
        &self,
        id: FaceId,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Error> {
        let face = self.body.face(id).ok_or(Error::Defect)?;
        let foot =
            scx_bodyq::face_uv(&self.body, id, p, budget, stop).map_err(super::query_error)?;
        if foot.side != Some(scx_brep::UvSide::Inside) {
            return Ok(None);
        }
        scx_field::charge(budget, stop, 1)?;
        let Some(b) = Extent2d::from_point(foot.uv).and_then(|uv| face.surface().box_over(uv))
        else {
            return Ok(None);
        };
        // Retain the record of this face and the body's resolution,
        // even though the parameter is strictly inside the face.
        let acc = face.accuracy().map_or(0., |a| a.length().mm());
        let margin = (acc + self.body.resolution().zone().mm()).next_up();
        Ok(Some((b.radius_upper(p) + margin).next_up()))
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
            // halfspace can still give a finite lower bound. Read the
            // snapshot's own box, which holds all it was registered with.
            Err(Error::Unknown) => {
                let gap = Extent3d::from_corners(self.bounds.min.into(), self.bounds.max.into())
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
            if let Some(DistanceLimit::Sign {
                member: Some(Entity::Face(id)),
            }) = limit
                && let Some(radius) = self.coincident_radius(id, p, budget, stop)?
            {
                upper = upper.min(radius);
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
            match self.classify_at(p, budget, stop) {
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
    use scx_curve::{AngleAxis, AngleLine2, arcs::Arcs};
    use scx_num::{extent1d::Extent1d, frame::Sense, math::HALF_PI};

    #[test]
    fn angular_rounding_must_not_hide_pole_overrun() -> Result<(), Error> {
        let step = f64::EPSILON / 4.;
        for sense in [Sense::Forward, Sense::Reversed] {
            let pole = sense.sign() * HALF_PI;
            assert_eq!(pole + sense.sign() * step, pole);
            let line = AngleLine2::new(Arcs::half(), AngleAxis::V, pole, sense, 0., 0.)
                .map_err(|_| Error::Invalid)?;
            let inside = |end| -> Result<bool, Error> {
                let trim = UseGeom::Pcurve {
                    curve: Curve2::AngleLine(line),
                    interval: Extent1d::new(-1., end).ok_or(Error::Invalid)?,
                };
                Ok(trim.overrun(ParamAxis::V, 0., true, 0.).is_some()
                    && trim.overrun(ParamAxis::V, 1., false, 0.).is_some())
            };
            assert!(!inside(step)?);
            assert!(inside(-step)?);
            assert!(inside(0.)?);
        }
        Ok(())
    }
}
