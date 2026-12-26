// Written for solidcorex. Apache-2.0.
//! Evidence for a closed ball translated along one straight segment.
//! All inputs must use the same local millimetre frame. Include any
//! required allowance in the radius. No holder or machine model is implied.

use crate::native::BrepSolid;
use scx_algo::geom::triangle::segment_distance;
use scx_brep::{Face, FaceId, UvSide};
use scx_field::{Aabb, Error, Field, Interval, Vec3, charge};
use scx_field_eval::{Interference, interference_with_budget};
use scx_num::{
    budget::{Budget, Stop},
    extent2d::Extent2d,
    extent3d::Extent3d,
    interval::Ivl,
    units::Length,
    vector3d::Point3,
};

/// The swept volume is a capsule, including both endpoint balls.
#[derive(Clone, Copy, Debug)]
pub struct BallSweep {
    from: Point3,
    to: Point3,
    radius: f64,
}

/// One-sided evidence against a validated closed B-rep.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Separation {
    /// Strict separation over the entire sweep.
    Separated,
    /// Neither centre endpoint was proved outside the solid.
    NoExteriorAnchor,
    /// Could not exclude this face. Contact and inconclusive bounds
    /// both lead here. The face ID belongs to the input snapshot.
    Unresolved(FaceId),
}

impl BallSweep {
    /// Both centres must be finite and the radius strictly positive.
    /// Identical endpoints test a stationary ball.
    pub fn new(from: Point3, to: Point3, radius: Length) -> Result<Self, Error> {
        let radius = radius.mm();
        if !from.is_finite() || !to.is_finite() || !radius.is_finite() || radius <= 0. {
            return Err(Error::Invalid);
        }
        Ok(Self { from, to, radius })
    }

    /// Outward-rounded box enclosing every placement of the ball.
    pub fn bounds(self) -> Result<Aabb, Error> {
        let r = Ivl::new(-self.radius, self.radius);
        let mut cell = Aabb {
            min: self.from.to_array(),
            max: self.to.to_array(),
        };
        for (a, b) in cell.min.iter_mut().zip(&mut cell.max) {
            let axis = Ivl::new(a.min(*b), a.max(*b)).add_ulp(r);
            if !axis.is_finite() {
                return Err(Error::Unknown);
            }
            (*a, *b) = (axis.lo, axis.hi);
        }
        Ok(cell)
    }

    /// Compare the swept volume with a stable, negative-inside field.
    /// Only its conservative bounds are needed. No assumption relates
    /// the field level to Euclidean distance. See [`Interference`] for
    /// strict overlap, separation and unresolved contact. The tolerance
    /// controls subdivision, never the requested physical allowance.
    pub fn against_field(
        self,
        field: &dyn Field,
        tolerance: Length,
        max_cells: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Interference, Error> {
        interference_with_budget(
            &Capsule(self),
            field,
            self.bounds()?,
            tolerance,
            max_cells,
            budget,
            stop,
        )
    }

    // Distance to a closed set is 1-Lipschitz. Enclose the distance
    // from the box centre to the segment and widen by the box radius.
    // The segment's coordinate hull gives an additional lower bound
    // even for very long, thin boxes or an ill-conditioned projection.
    fn range(self, b: Extent3d) -> Ivl {
        let c = b.mid();
        let r = b.radius_upper(c);
        let mut d = segment_distance(c, self.from, self.to).add_ulp(Ivl::new(-r, r));
        d.lo = d.lo.max(0.);
        for ((a, z), (lo, hi)) in self
            .from
            .to_array()
            .into_iter()
            .zip(self.to.to_array())
            .zip(b.min().to_array().into_iter().zip(b.max().to_array()))
        {
            let delta = Ivl::new(a.min(z), a.max(z)).sub_ulp(Ivl::new(lo, hi));
            d.lo = d.lo.max(delta.mig());
        }
        d.sub_ulp(Ivl::from(self.radius))
    }

    /// Establish separation from a validated bounded solid without
    /// assigning a sign from a numerical closest point. At least one
    /// centre endpoint must lie strictly outside the body's box. From
    /// there, the connected capsule cannot enter material without meeting
    /// the boundary. Exclude every face over its trim cover, including
    /// the resolution and rim records. A stalled proof stays unresolved.
    ///
    /// Charges one unit for entry, each face and use, each UV cell and
    /// each use per trim check. Spline boxes also charge the control count.
    /// Cancellation and shared work exhaustion return errors.
    pub fn against_brep(
        self,
        solid: &BrepSolid,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Separation, Error> {
        charge(budget, stop, 1)?;
        let bounds = solid.spatial_bounds();
        let outside = |p: Point3| {
            p.to_array()
                .into_iter()
                .zip(bounds.min.into_iter().zip(bounds.max))
                .any(|(x, (a, b))| x < a || x > b)
        };
        if !outside(self.from) && !outside(self.to) {
            return Ok(Separation::NoExteriorAnchor);
        }
        let zone = solid.body().resolution().zone().mm();
        for face in solid.body().faces() {
            if !self.excludes(face, zone, budget, stop)? {
                return Ok(Separation::Unresolved(face.id()));
            }
        }
        Ok(Separation::Separated)
    }

    fn excludes(
        self,
        face: Face<'_>,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Error> {
        charge(budget, stop, 1)?;
        let mut uses = 0;
        for _ in face.uses() {
            charge(budget, stop, 1)?;
            uses += 1;
        }
        // Check the trim reach before relying on a spline box or on
        // the body's exterior anchor. An open end can clip uv_cover.
        let (cover, controls) = match face.surface() {
            scx_surface::Surface::Nurbs(n) => {
                let Some(cover) = face.net_reach() else {
                    return Ok(false);
                };
                if !cover.is_contained_by(&n.domain(), 0.)
                    || !face.uv_box().is_some_and(|b| cover.is_contained_by(&b, 0.))
                {
                    return Ok(false);
                }
                (Some(cover), n.points().points().len() as u64)
            }
            scx_surface::Surface::Procedural(_) => return Ok(false),
            _ => (face.uv_cover(), 0),
        };
        // This box already includes the source accuracy and resolution.
        if face.bounding_box().is_some_and(|b| self.range(b).lo > 0.) {
            return Ok(true);
        }
        let Some(cover) = cover else { return Ok(false) };
        let rim = face.rim_accuracy().map_or(0., |a| a.length().mm());
        let margin = Ivl::from(zone).add_ulp(Ivl::from(rim)).hi;
        let mut sides = face.cell_sides();
        let mut stack = vec![(cover, 0)];
        // Depth first. Bound unresolved work even for an unlimited caller.
        for _ in 0..8192 {
            let Some((cell, depth)) = stack.pop() else {
                return Ok(true);
            };
            charge(budget, stop, 1 + controls)?;
            if face
                .surface()
                .box_over(cell)
                .is_some_and(|b| self.range(b).lo > margin)
            {
                continue;
            }
            charge(budget, stop, uses)?;
            if sides.side_of(cell) == Some(UvSide::Outside) {
                continue;
            }
            let (lo, m, hi) = (cell.min(), cell.mid(), cell.max());
            if depth == 16 || !(lo.x < m.x && m.x < hi.x && lo.y < m.y && m.y < hi.y) {
                return Ok(false);
            }
            for (u0, u1) in [(lo.x, m.x), (m.x, hi.x)] {
                for (v0, v1) in [(lo.y, m.y), (m.y, hi.y)] {
                    let Some(child) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                        return Ok(false);
                    };
                    stack.push((child, depth + 1));
                }
            }
        }
        Ok(stack.is_empty())
    }
}

// Deliberately enclosure-only. The interference traversal never samples.
struct Capsule(BallSweep);

impl Field for Capsule {
    fn sample(&self, _: Vec3) -> Result<f64, Error> {
        Err(Error::Unsupported)
    }

    fn bounds_with(&self, cell: Aabb, budget: &mut Budget, stop: &Stop) -> Result<Interval, Error> {
        charge(budget, stop, 1)?;
        let [lo, hi] = cell.corners();
        let b = Extent3d::from_corners(lo, hi).ok_or(Error::Invalid)?;
        let d = self.0.range(b);
        Ok(Interval { lo: d.lo, hi: d.hi })
    }
}
