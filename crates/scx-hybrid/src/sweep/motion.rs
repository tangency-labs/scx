// Written for solidcorex. Apache-2.0.
//! Check a union of balls under a caller-defined continuous rigid motion.
//!
//! Each ball stays fixed in the tool frame. For a ball whose centre is R mm
//! from the frame origin, a translation speed v and full turning rate w
//! bound the centre's speed by v + R w. Rotating a sphere about its own
//! centre leaves it unchanged. A single enclosing ball can therefore cover a
//! whole time interval, including both ends. See [`Motion`] for assumptions.

mod enclosure;

use super::{
    Aabb, BallSweep, BrepSolid, Budget, Error, FaceId, Field, Interference, Length, Stop, charge,
};
use crate::NativeSolid;
use enclosure::Placement;
use scx_num::{extent1d::Extent1d, frame::Frame, interval::norm3_upper, vector3d::Vec3};
use std::collections::VecDeque;

/// A positive-radius closed ball in the moving tool frame.
#[derive(Clone, Copy, Debug)]
pub struct ToolBall {
    offset: Vec3,
    arm: f64,
    radius: f64,
}

impl ToolBall {
    /// The offset is the vector from the tool origin to the centre in mm.
    /// Include any physical allowance in the model radius.
    pub fn new(offset: Vec3, radius: Length) -> Result<Self, Error> {
        let radius = radius.mm();
        if !offset.is_finite() || !radius.is_finite() || radius <= 0. {
            return Err(Error::Invalid);
        }
        let arm = norm3_upper(offset.to_array());
        if !arm.is_finite() {
            return Err(Error::Unknown);
        }
        Ok(Self {
            offset,
            arm,
            radius,
        })
    }
}

/// An approximate tool-to-part placement with caller-supplied error bounds.
/// Zero error asserts exact agreement with the intended pose.
#[derive(Clone, Copy, Debug)]
pub struct Pose {
    /// Origin and local basis expressed in the part frame.
    pub frame: Frame,
    /// Euclidean distance from the returned origin to the true one, in mm.
    pub origin_error: Length,
    /// Upper bound on the operator norm of the difference between the
    /// returned basis and the intended rotation. Include errors in the
    /// actual x, y and z columns returned by the frame, including rounding
    /// of the derived y axis. Dimensionless.
    pub basis_error: f64,
}

/// Finite, nonnegative bounds over an entire closed parameter interval.
#[derive(Clone, Copy, Debug)]
pub struct Rates {
    /// Speed of the origin in mm per parameter unit.
    pub translation: f64,
    /// Full angular speed in radians per parameter unit, including roll.
    pub rotation: f64,
}

/// A single, stable rigid trajectory. Origins and orientations can vary
/// independently. For any two parameters in the requested span, bound
/// origin displacement and relative rotation angle by the corresponding
/// rate times their parameter difference. Endpoint differences alone do
/// not generally bound the rates. Discontinuous jumps are out of scope.
///
/// Each callback costs one unit. Charge any variable work to the supplied
/// budget and poll the same stop flag. A callback error aborts the query.
/// The caller is responsible for the bounds and for covering the tool.
pub trait Motion {
    /// Approximate placement at a parameter, including its error.
    fn pose(&self, t: f64, budget: &mut Budget, stop: &Stop) -> Result<Pose, Error>;
    /// Bound both rates throughout this span, including any reversals.
    fn rates(&self, span: Extent1d, budget: &mut Budget, stop: &Stop) -> Result<Rates, Error>;
}

/// Why a part of a sweep could not be resolved.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Reason {
    /// Contact, insufficient spatial resolution or missing field bounds.
    Field,
    /// The first face in ID order that could not be excluded from the
    /// enclosing ball over this span. This can occur without contact.
    Boundary(FaceId),
    /// Boundary exclusion alone cannot distinguish inside from outside.
    NoExteriorAnchor,
}

/// Evidence refers to the union of the supplied balls. If they only cover
/// the physical tool, their overlap can be a false positive for that tool.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Outcome {
    /// Every ball stays strictly separated over the full parameter domain.
    Separated,
    /// A strictly overlapping modeled ball at one parameter. There may
    /// have been earlier contact. Ball indices follow the supplied order.
    Overlap {
        /// Zero-based index of the ball.
        ball: usize,
        /// Parameter of the witness pose.
        at: f64,
        /// A closed box strictly inside both the target and the modeled
        /// ball at this pose. It can be a single point.
        witness: Aabb,
    },
    /// One unresolved case. There may be others.
    Unresolved {
        /// Zero-based index of the ball.
        ball: usize,
        /// Closed interval requiring further analysis.
        span: Extent1d,
        /// Evidence that was missing.
        reason: Reason,
    },
}

/// Result of checking one ball cover against one target.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Report {
    /// Number of time intervals checked, including parents.
    pub spans: usize,
    /// Geometric evidence for the modeled balls.
    pub outcome: Outcome,
}

/// A nonempty tool model moving through a finite parameter domain.
pub struct BallPath<'a> {
    cover: &'a [ToolBall],
    motion: &'a dyn Motion,
    domain: Extent1d,
    max_spans: usize,
}

enum Check {
    Clear,
    Hit(Aabb),
    Pending(Reason),
}

impl<'a> BallPath<'a> {
    /// Set the positive time-interval cap. The search bisects in breadth
    /// first order, admitting both children together. A point domain checks
    /// a single pose without a rate callback.
    pub fn new(
        cover: &'a [ToolBall],
        motion: &'a dyn Motion,
        domain: Extent1d,
        max_spans: usize,
    ) -> Result<Self, Error> {
        if cover.is_empty() || max_spans == 0 {
            return Err(Error::Invalid);
        }
        Ok(Self {
            cover,
            motion,
            domain,
            max_spans,
        })
    }

    /// Check a stable negative-inside field using only conservative bounds.
    /// Each enclosing or contracted ball gets at most `max_cells` spatial
    /// cells. Spatial and temporal caps can leave uncertainty. Exhaustion of
    /// shared work and cancellation abort the whole operation.
    pub fn against_field(
        &self,
        field: &dyn Field,
        tolerance: Length,
        max_cells: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Report, Error> {
        if max_cells == 0 || !tolerance.mm().is_finite() || tolerance.mm() <= 0. {
            return Err(Error::Invalid);
        }
        self.check(budget, stop, |_, placement, budget| {
            let outer = placement
                .outer
                .against_field(field, tolerance, max_cells, budget, stop)?;
            if matches!(outer, Interference::Separated { .. }) {
                return Ok(Check::Clear);
            }
            // An overlap of the outer ball can lie off the actual path.
            // Only the contracted ball is contained in the midpoint pose.
            if let Some(inner) = placement.inner {
                let overlap = if inner.radius == placement.outer.radius {
                    outer
                } else {
                    inner.against_field(field, tolerance, max_cells, budget, stop)?
                };
                if let Interference::Overlap { witness, .. } = overlap {
                    return Ok(Check::Hit(witness));
                }
            }
            Ok(Check::Pending(Reason::Field))
        })
    }

    /// Check a validated bounded solid in the part frame. Exclude every
    /// trimmed face throughout the path. Each ball needs an exterior anchor
    /// for its own connected trajectory. An enclosing ball reaching outside
    /// the body's box or a positive signed-distance bound at its centre
    /// supplies one once all boundary faces are excluded. A lower bound
    /// exceeding the enclosing radius already excludes the entire ball.
    /// A strictly negative bound at a point inside the moving ball can
    /// establish overlap. Many solids only supply coarse box bounds.
    pub fn against_brep(
        &self,
        solid: &BrepSolid,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Report, Error> {
        let bounds = solid.spatial_bounds();
        let mut anchored = Vec::new();
        let mut report = self.check(budget, stop, |i, placement, budget| {
            if i == anchored.len() {
                anchored.push(false);
            }
            let anchor = anchored.get_mut(i).ok_or(Error::Defect)?;
            let p = placement.outer.from.to_array();
            let mut outside = super::outside(placement.outer.from, bounds);
            if !outside {
                let cell = Aabb { min: p, max: p };
                match solid.distance_range_with(cell, budget, stop) {
                    // This is a signed Euclidean enclosure from the
                    // native solid, including its resolution allowance.
                    Ok(d) if d.lo > placement.outer.radius => {
                        *anchor = true;
                        return Ok(Check::Clear);
                    }
                    Ok(d) if d.hi < 0. && placement.inner.is_some() => return Ok(Check::Hit(cell)),
                    Ok(d) => outside = d.lo > 0.,
                    Err(Error::Unknown | Error::Unsupported) => (),
                    Err(e) => return Err(e),
                }
            }
            if let Some(id) = placement.outer.boundary_candidate(solid, budget, stop)? {
                return Ok(Check::Pending(Reason::Boundary(id)));
            }
            // An enclosing ball disjoint from the boundary connects
            // any exterior point in it to the true ball at this pose.
            *anchor |= outside || placement.reaches_exterior(bounds);
            Ok(Check::Clear)
        })?;
        if report.outcome == Outcome::Separated {
            for (ball, found) in anchored.into_iter().enumerate() {
                charge(budget, stop, 1)?;
                if !found {
                    report.outcome = Outcome::Unresolved {
                        ball,
                        span: self.domain,
                        reason: Reason::NoExteriorAnchor,
                    };
                    break;
                }
            }
        }
        completed(Ok(report), stop)
    }

    fn check(
        &self,
        budget: &mut Budget,
        stop: &Stop,
        mut test: impl FnMut(usize, Placement, &mut Budget) -> Result<Check, Error>,
    ) -> Result<Report, Error> {
        let mut queue = VecDeque::from([self.domain]);
        let mut spans = 0;
        let mut unresolved = None;
        while let Some(span) = queue.pop_front() {
            spans += 1;
            let (a, b) = (span.min(), span.max());
            let mid = a.midpoint(b);
            charge(budget, stop, 1)?;
            let pose = completed(self.motion.pose(mid, budget, stop), stop)?;
            let rates = if a == b {
                Rates {
                    translation: 0.,
                    rotation: 0.,
                }
            } else {
                charge(budget, stop, 1)?;
                completed(self.motion.rates(span, budget, stop), stop)?
            };
            let sample = enclosure::Sample::new(pose, rates, span, mid)?;
            let mut pending = None;
            for (ball, tool) in self.cover.iter().enumerate() {
                charge(budget, stop, 1)?;
                match completed(test(ball, sample.place(*tool)?, budget), stop)? {
                    Check::Clear => (),
                    Check::Hit(witness) => {
                        return Ok(Report {
                            spans,
                            outcome: Outcome::Overlap {
                                ball,
                                at: mid,
                                witness,
                            },
                        });
                    }
                    Check::Pending(reason) => {
                        pending.get_or_insert(Outcome::Unresolved { ball, span, reason });
                    }
                }
            }
            if let Some(case) = pending {
                let left = self.max_spans - spans - queue.len();
                if left >= 2
                    && a < mid
                    && mid < b
                    && (rates.translation > 0. || rates.rotation > 0.)
                {
                    queue.push_back(Extent1d::new(a, mid).ok_or(Error::Defect)?);
                    queue.push_back(Extent1d::new(mid, b).ok_or(Error::Defect)?);
                } else {
                    unresolved.get_or_insert(case);
                }
            }
        }
        completed(
            Ok(Report {
                spans,
                outcome: unresolved.unwrap_or(Outcome::Separated),
            }),
            stop,
        )
    }
}

// A stop raised in a callback takes precedence over soft uncertainty.
fn completed<T>(result: Result<T, Error>, stop: &Stop) -> Result<T, Error> {
    if matches!(result, Ok(_) | Err(Error::Unknown | Error::Unsupported)) && stop.is_set() {
        return Err(Error::Cancelled);
    }
    result
}
