// Written for solidcorex. Apache-2.0.
//! A directed comparison with the signed distance to one stored solid.
use super::{BrepSolid, Budget, Error, Extent3d, Length, Point3, Stop, point};

/// Comparison of signed distance d to a nonnegative radius r.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Threshold {
    /// d > r. The closed ball is disjoint from the solid.
    Farther,
    /// d ≤ r, including tangency and centres in the solid.
    Within,
    /// No comparison was proved. This does not imply contact.
    Undecided,
}

impl BrepSolid {
    /// Compare signed distance at `p` with a nonnegative radius in local
    /// millimetres. The comparison concerns the stored solid. Allow for
    /// import and placement uncertainty separately.
    ///
    /// A face box wholly inside the ball proves contact or overlap. When
    /// every face misses the ball, an outside centre proves separation.
    /// If a cylinder or sphere box overlaps, test its support and rim. An
    /// inside centre always gives `Within`. An unproved trim domain or
    /// missing boxes leave the answer undecided.
    ///
    /// Charge one unit to enter, one per visited node or box and one
    /// per edge use checked on a round face. When
    /// needed, charge one more and the cost of a point classification.
    /// A recognised primitive uses its own point bounds after entry.
    ///
    /// # Errors
    /// Invalid input, cancellation, exhaustion or a kernel failure.
    pub fn distance_threshold_at(
        &self,
        p: Point3,
        radius: Length,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Threshold, Error> {
        point(p.to_array())?;
        let r = radius.mm();
        if !r.is_finite() || r < 0. {
            return Err(Error::Invalid);
        }
        scx_field::charge(budget, stop, 1)?;
        let Some(boxes) = self
            .boxes
            .as_deref()
            .filter(|_| self.point_domains_proved())
        else {
            return Ok(Threshold::Undecided);
        };
        let mut outside = false;
        for (x, (a, b)) in p
            .to_array()
            .into_iter()
            .zip(self.bounds.min.into_iter().zip(self.bounds.max))
        {
            if (a - x).max(x - b).next_down() > r {
                return Ok(Threshold::Farther);
            }
            outside |= x <= a || x >= b;
        }
        if self.primitive.is_some() {
            let bounds = self.distance_bounds_at(p, budget, stop)?;
            return Ok(if bounds.lo > r {
                Threshold::Farther
            } else if bounds.hi <= r {
                Threshold::Within
            } else {
                Threshold::Undecided
            });
        }

        let mut test = Ball::new(p, r);
        if let Some(index) = &self.index {
            index.test_ball(self, boxes, &mut test, budget, stop)?;
        } else {
            for (i, b) in boxes.iter().enumerate() {
                scx_field::charge(budget, stop, 1)?;
                if test.keep(b) && test.visit(b, |p, r| self.round_clear(i, p, r, budget, stop))? {
                    break;
                }
            }
        }
        // A failed gap test does not imply contact. Classification can
        // still settle such a case if the centre lies in the material.
        let mut answer = test.result;
        if !outside && answer != Threshold::Within {
            scx_field::charge(budget, stop, 1)?;
            answer = match scx_bodyq::classify_point(&self.body, p, budget, stop)
                .map_err(super::query_error)
            {
                Ok(scx_bodyq::PointClass::In(id)) => {
                    if self.body.region(id).ok_or(Error::Defect)?.is_solid() {
                        Threshold::Within
                    } else {
                        answer
                    }
                }
                Ok(_) | Err(Error::Unknown | Error::Unsupported) => Threshold::Undecided,
                Err(e) => return Err(e),
            };
        }
        stop.check().map_err(|_| Error::Cancelled)?;
        Ok(answer)
    }

    // A trim can only remove points from the support. The stored 3D
    // edges and vertices can stand off it, so exclude them separately.
    pub(super) fn round_clear(
        &self,
        i: usize,
        p: Point3,
        r: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Error> {
        use scx_surface::Surface;
        let id = *self.faces.get(i).ok_or(Error::Defect)?;
        let face = self.body.face(id).ok_or(Error::Defect)?;
        let gap = match face.surface() {
            Surface::Cylinder(wall) => {
                let Ok(c) = super::cylinder_face(&self.body, id) else {
                    return Ok(false);
                };
                super::support::cylinder(c, wall.frame(), p)
            }
            Surface::Sphere(s) => super::support::sphere(s, p),
            _ => return Ok(false),
        };
        if !gap.is_finite() || gap.mig() <= r {
            return Ok(false);
        }
        for u in face.uses() {
            scx_field::charge(budget, stop, 1)?;
            let edge = u.edge();
            for b in [
                edge.bounding_box(),
                edge.start().bounding_box(),
                edge.end().bounding_box(),
            ] {
                if !b.is_some_and(|b| super::index::gap(&b, p) > r) {
                    return Ok(false);
                }
            }
        }
        let rim = face.rim_accuracy().map_or(0., |a| a.length().mm());
        let margin = (rim + self.body.resolution().zone().mm()).next_up();
        Ok(gap.mig() > (r + margin).next_up())
    }
}

// Before classification Farther means only that the boundary misses
// the ball. Equality of the lower bound never proves separation.
pub(super) struct Ball {
    p: Point3,
    radius: f64,
    result: Threshold,
}

impl Ball {
    fn new(p: Point3, radius: f64) -> Self {
        Self {
            p,
            radius,
            result: Threshold::Farther,
        }
    }

    pub(super) fn keep(&self, b: &Extent3d) -> bool {
        b.separation_lower(self.p) <= self.radius
    }

    // The caller has checked the single-axis gaps.
    // A nonempty face contributes a boundary point. The whole box
    // fitting inside the ball proves Within regardless of its sign.
    pub(super) fn visit(
        &mut self,
        b: &Extent3d,
        clear: impl FnOnce(Point3, f64) -> Result<bool, Error>,
    ) -> Result<bool, Error> {
        let r = self.radius;
        let p = self.p;
        let near = |x: f64, lo: f64, hi: f64| (x - lo).max(hi - x) <= r;
        if near(p.x, b.x_min(), b.x_max())
            && near(p.y, b.y_min(), b.y_max())
            && near(p.z, b.z_min(), b.z_max())
            && b.radius_upper(p) <= r
        {
            self.result = Threshold::Within;
            return Ok(true);
        }
        if self.result == Threshold::Farther && super::index::gap(b, p) <= r && !clear(p, r)? {
            self.result = Threshold::Undecided;
        }
        Ok(false)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn threshold_never_rounds_a_corner_tie_into_separation() -> Result<(), Error> {
        for shift in [0., 1099511627776.] {
            let b = Extent3d::from_point(Point3::new(shift, shift, shift)).ok_or(Error::Defect)?;
            let p = Point3::new(shift + 3., shift + 4., shift);
            for radius in [4.9, 5., 5.1] {
                let mut ball = Ball::new(p, radius);
                ball.visit(&b, |_, _| Ok(false))?;
                if radius < 5. {
                    assert_eq!(ball.result, Threshold::Farther);
                } else {
                    assert_ne!(ball.result, Threshold::Farther);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn threshold_keeps_looking_after_an_open_box() -> Result<(), Error> {
        let p = Point3::new(0., 0., 0.);
        let mut ball = Ball::new(p, 1.);
        let open = Extent3d::from_corners(p, Point3::new(3., 0., 0.)).ok_or(Error::Defect)?;
        assert!(!ball.visit(&open, |_, _| Ok(false))?);
        assert_eq!(ball.result, Threshold::Undecided);
        let close = Extent3d::from_point(Point3::new(0.5, 0., 0.)).ok_or(Error::Defect)?;
        assert!(ball.visit(&close, |_, _| Ok(false))?);
        assert_eq!(ball.result, Threshold::Within);
        Ok(())
    }
}
