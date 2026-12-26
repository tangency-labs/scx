// Written for solidcorex. Apache-2.0.
//! A directed comparison with the signed distance to one stored solid.
use super::{BrepSolid, Budget, Error, Extent3d, Ivl, Length, Point3, Stop, point};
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
    /// Compare the signed distance at `p` with a nonnegative `radius` in
    /// local millimetres. Bounds concern the registered geometry only.
    /// The caller accounts for any import or placement uncertainty.
    ///
    /// For a general body try to separate the ball from every boundary
    /// box and find a coordinate ray to infinity that misses them all.
    /// Otherwise compare the independent [point bounds](Self::distance_bounds_at).
    /// Never decide from a numerical closest point. Missing or unverified
    /// face enclosures leave the comparison undecided.
    ///
    /// One unit to enter, one per visited tree node or box, plus the
    /// point bounds' work when needed. A primitive needs no tree walk.
    ///
    /// # Errors
    /// Invalid coordinates or radius, cancellation, exhausted work or a
    /// kernel failure. No partial result is returned on error.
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
        if !self.report_domains || self.boxes.is_none() {
            return Ok(Threshold::Undecided);
        }
        // An entire ball beyond one outer plane needs no face walk.
        let outside = p
            .to_array()
            .into_iter()
            .zip(self.bounds.min.into_iter().zip(self.bounds.max))
            .any(|(x, (a, b))| (a - x).max(x - b).next_down() > r);
        if outside || (self.primitive.is_none() && self.excludes_ball(p, r, budget, stop)?) {
            stop.check().map_err(|_| Error::Cancelled)?;
            return Ok(Threshold::Farther);
        }
        let bounds = self.distance_bounds_at(p, budget, stop)?;
        Ok(if bounds.lo > r {
            Threshold::Farther
        } else if bounds.hi <= r {
            Threshold::Within
        } else {
            Threshold::Undecided
        })
    }

    fn excludes_ball(
        &self,
        p: Point3,
        r: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Error> {
        let boxes = self.boxes.as_deref().ok_or(Error::Defect)?;
        let mut rays = Rays::new(p, r);
        if let Some(index) = &self.index {
            return index.escape(boxes, &mut rays, budget, stop);
        }
        for b in boxes {
            scx_field::charge(budget, stop, 1)?;
            if !rays.exclude(b) {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

// The two bits per axis denote rays from p that no visited box has
// blocked. A ray on a box side counts as blocked. Only a leaf may
// remove a ray; its parent's box can cover empty space.
pub(super) struct Rays {
    p: Point3,
    radius: f64,
    free: u8,
}

impl Rays {
    fn new(p: Point3, radius: f64) -> Self {
        Self {
            p,
            radius,
            free: 63,
        }
    }

    fn blocked(&self, b: &Extent3d) -> u8 {
        let a = b.min();
        let c = b.max();
        let p = self.p;
        let x = a.x <= p.x && p.x <= c.x;
        let y = a.y <= p.y && p.y <= c.y;
        let z = a.z <= p.z && p.z <= c.z;
        let axis = |lo, v, hi| u8::from(lo <= v) | (u8::from(v <= hi) << 1);
        let mut rays = 0;
        if y && z {
            rays |= axis(a.x, p.x, c.x);
        }
        if x && z {
            rays |= axis(a.y, p.y, c.y) << 2;
        }
        if x && y {
            rays |= axis(a.z, p.z, c.z) << 4;
        }
        rays
    }

    // A single separating coordinate usually suffices. Test diagonal
    // gaps with outward arithmetic before giving up on an edge or corner.
    fn far(&self, b: &Extent3d) -> bool {
        if b.separation_lower(self.p) > self.radius {
            return true;
        }
        let d2 = |x: f64, a: f64, c: f64| Ivl::from(x).sub_ulp(Ivl::new(a, c)).square();
        let (a, c, p) = (b.min(), b.max(), self.p);
        d2(p.x, a.x, c.x)
            .add_ulp(d2(p.y, a.y, c.y))
            .add_ulp(d2(p.z, a.z, c.z))
            .lo
            > Ivl::from(self.radius).square().hi
    }

    pub(super) fn skip(&self, b: &Extent3d) -> bool {
        self.blocked(b) & self.free == 0 && self.far(b)
    }

    pub(super) fn exclude(&mut self, b: &Extent3d) -> bool {
        self.free &= !self.blocked(b);
        self.free != 0 && self.far(b)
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
            assert!(Rays::new(p, 4.9).skip(&b));
            assert!(!Rays::new(p, 5.).skip(&b));
            assert!(!Rays::new(p, 5.).exclude(&b));
        }
        Ok(())
    }

    #[test]
    fn six_misses_of_the_ball_can_still_block_all_rays() -> Result<(), Error> {
        let mut rays = Rays::new(Point3::ORIGIN, 0.5);
        for (i, p) in [
            [1., 0., 0.],
            [-1., 0., 0.],
            [0., 1., 0.],
            [0., -1., 0.],
            [0., 0., 1.],
            [0., 0., -1.],
        ]
        .into_iter()
        .enumerate()
        {
            let b = Extent3d::from_point(Point3::from(p)).ok_or(Error::Defect)?;
            assert!(rays.far(&b));
            assert!(!rays.skip(&b));
            assert_eq!(rays.exclude(&b), i < 5);
        }
        Ok(())
    }
}
