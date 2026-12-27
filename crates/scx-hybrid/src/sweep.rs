// Written for solidcorex. Apache-2.0.
//! Evidence for a closed ball translated along a segment or a polyline.
//! For a ball cover moving under a general rigid trajectory, see [`motion`].
//! All inputs must use the same local millimetre frame. Include any
//! required allowance in the radius. No holder or machine model is implied.

pub mod motion;

use crate::native::BrepSolid;
use scx_algo::geom::triangle::segment_distance;
use scx_brep::{EdgeShape, Face, FaceId, UseGeom, UvSide};
use scx_curve::{AngleAxis, Curve2};
use scx_field::{Aabb, Error, Field, Interval, Vec3, charge};
use scx_field_eval::{Interference, interference_with_budget};
use scx_num::{
    budget::{Budget, Stop},
    domain::ParamDomain,
    extent1d::Extent1d,
    extent2d::Extent2d,
    extent3d::Extent3d,
    interval::Ivl,
    units::Length,
    vector3d::Point3,
};
use scx_nurbs_surface::ParamAxis;

fn outside(point: Point3, bounds: Aabb) -> bool {
    point
        .to_array()
        .into_iter()
        .zip(bounds.min.into_iter().zip(bounds.max))
        .any(|(x, (a, b))| x < a || x > b)
}

// An angle line with constant height often lies at the end of a
// revolution. Its general interval enclosure widens across that end.
fn within(geom: &UseGeom, axis: ParamAxis, span: Extent1d) -> bool {
    if let UseGeom::Pcurve {
        curve: Curve2::AngleLine(line),
        ..
    } = geom
        && line.rate() == 0.
        && matches!(
            (line.axis(), axis),
            (AngleAxis::U, ParamAxis::V) | (AngleAxis::V, ParamAxis::U)
        )
    {
        return span.min() <= line.other() && line.other() <= span.max();
    }
    geom.stays(axis, span.min(), true) && geom.stays(axis, span.max(), false)
}

/// The swept volume is a capsule, including both endpoint balls.
#[derive(Clone, Copy, Debug)]
pub struct BallSweep {
    from: Point3,
    to: Point3,
    radius: f64,
}

/// One-sided evidence against a validated closed B-rep.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Separation {
    /// Strict separation over the entire sweep.
    Separated,
    /// No centre in the supplied point list was proved outside the solid.
    NoExteriorAnchor,
    /// First face in ID order that could not be excluded on the first
    /// unresolved segment, in the input snapshot. Contact and inconclusive
    /// bounds both lead here. This need not be the nearest face or one
    /// actually hit.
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
    /// the resolution and rim records, and every edge and vertex by its own
    /// record. A stalled proof stays unresolved.
    ///
    /// Charges one unit for entry, each face, each UV cell and each use per
    /// trim check. Each use costs two units and one for each piece of its edge. Spline boxes also charge the control count.
    /// Cancellation and shared work exhaustion return errors.
    pub fn against_brep(
        self,
        solid: &BrepSolid,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Separation, Error> {
        charge(budget, stop, 1)?;
        let bounds = solid.spatial_bounds();
        if !outside(self.from, bounds) && !outside(self.to, bounds) {
            return Ok(Separation::NoExteriorAnchor);
        }
        Ok(match self.boundary_candidate(solid, budget, stop)? {
            Some(id) => Separation::Unresolved(id),
            None => Separation::Separated,
        })
    }

    /// Check a constant-radius ball along a connected polyline of at least
    /// two finite centres against one unchanged, validated bounded solid.
    /// Any vertex outside the body's box anchors the whole path. Adjacent
    /// closed capsules share a ball at their common vertex, so once all
    /// boundary faces are excluded they lie in the same exterior region.
    ///
    /// Validate and charge every vertex before checking segments in input
    /// order. Each segment costs one unit plus the same face work as
    /// [`Self::against_brep`]. A repeated point tests a stationary ball.
    pub fn path_against_brep(
        points: &[Point3],
        radius: Length,
        solid: &BrepSolid,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Separation, Error> {
        if points.len() < 2 || !radius.mm().is_finite() || radius.mm() <= 0. {
            return Err(Error::Invalid);
        }
        let bounds = solid.spatial_bounds();
        let mut anchored = false;
        for &point in points {
            charge(budget, stop, 1)?;
            if !point.is_finite() {
                return Err(Error::Invalid);
            }
            anchored |= outside(point, bounds);
        }
        if !anchored {
            return Ok(Separation::NoExteriorAnchor);
        }
        for (&from, &to) in points.iter().zip(points.iter().skip(1)) {
            charge(budget, stop, 1)?;
            let segment = Self::new(from, to, radius)?;
            if let Some(id) = segment.boundary_candidate(solid, budget, stop)? {
                return Ok(Separation::Unresolved(id));
            }
        }
        Ok(Separation::Separated)
    }

    // Excluding the boundary alone cannot distinguish a clear trajectory
    // from one contained in material. Each caller supplies its own anchor.
    fn boundary_candidate(
        self,
        solid: &BrepSolid,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, Error> {
        let zone = solid.body().resolution().zone().mm();
        for face in solid.body().faces() {
            if !self.excludes(face, zone, budget, stop)?
                || !self.excludes_rim(face, zone, budget, stop)?
            {
                return Ok(Some(face.id()));
            }
        }
        Ok(None)
    }

    // A valid body's edge may leave its face, and a vertex its edges, by the sum of both
    // reaches, so no bound on the face's own surface holds them. Each stored curve and point
    // is kept off by its own reach. Two neighbours are then never far enough apart to let the
    // ball through between them.
    fn excludes_rim(
        self,
        face: Face<'_>,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Error> {
        for u in face.uses() {
            charge(budget, stop, 1)?;
            let edge = u.edge();
            for v in [edge.start(), edge.end()] {
                if !v.bounding_box().is_some_and(|b| self.range(b).lo > 0.) {
                    return Ok(false);
                }
            }
            if edge.bounding_box().is_some_and(|b| self.range(b).lo > 0.) {
                continue;
            }
            // A collapsed edge is its vertex, but its own record can be the wider one. Its box
            // is all there is to test.
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Ok(false);
            };
            let record = edge
                .geometry()
                .accuracy
                .as_deref()
                .map_or(0., |r| r.acc.length().mm());
            let margin = Ivl::from(zone).add_ulp(Ivl::from(record)).hi;
            let mut stack = vec![(interval.min(), interval.max(), 0)];
            for _ in 0..8192 {
                let Some((a, b, depth)) = stack.pop() else {
                    break;
                };
                charge(budget, stop, 1)?;
                let q = curve.enclose_over(a, b);
                let piece = (q.x.is_finite() && q.y.is_finite() && q.z.is_finite())
                    .then(|| Extent3d::from_bounds(q.x.lo, q.y.lo, q.z.lo, q.x.hi, q.y.hi, q.z.hi))
                    .flatten();
                if piece.is_some_and(|held| self.range(held).lo > margin) {
                    continue;
                }
                let m = 0.5 * (a + b);
                if depth == 16 || !(a < m && m < b) {
                    return Ok(false);
                }
                stack.push((a, m, depth + 1));
                stack.push((m, b, depth + 1));
            }
            if !stack.is_empty() {
                return Ok(false);
            }
        }
        Ok(true)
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
        let domain = match face.surface() {
            scx_surface::Surface::Procedural(_) | scx_surface::Surface::Sphere(_) => {
                Some(face.surface().domain())
            }
            _ => None,
        };
        let mut within_domain = true;
        for u in face.uses() {
            charge(budget, stop, 1)?;
            uses += 1;
            // The face box maps uv_box, which can clip bounded
            // directions at the ends. Verify the trims stay within them
            // before accepting the box. net_reach only handles NURBS.
            if let Some(d) = domain {
                for (axis, range) in [(ParamAxis::U, d.u), (ParamAxis::V, d.v)] {
                    if let ParamDomain::Bounded(span) = range
                        && !within(u.geom(), axis, span)
                    {
                        within_domain = false;
                    }
                }
            }
        }
        if !within_domain {
            // A meridian's interval may run past a pole. Even past it
            // the continuation is on the sphere. Accept only a box
            // mapping a full turn and both poles, with no trim pruning.
            return Ok(matches!(face.surface(), scx_surface::Surface::Sphere(_))
                && face.uv_box().is_some_and(|b| {
                    b.y_min() <= 0.
                        && b.y_max() >= 1.
                        && Ivl::from(b.x_max()).sub_ulp(Ivl::from(b.x_min())).lo >= 1.
                })
                && face.bounding_box().is_some_and(|b| self.range(b).lo > 0.));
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
            // The grown face box can exclude a distant procedural face.
            // There is no subdivision fallback for a box that still meets it.
            scx_surface::Surface::Procedural(_) => (None, 0),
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
