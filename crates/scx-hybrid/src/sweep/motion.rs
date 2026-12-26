// Written for solidcorex. Apache-2.0.
//! Check a union of balls under a caller-defined continuous rigid motion.
//!
//! Each ball stays fixed in the tool frame. For a ball whose centre is R mm
//! from the frame origin, a translation speed v and full turning rate w
//! bound the centre's speed by v + R w. Rotating a sphere about its own
//! centre leaves it unchanged. A single enclosing ball can therefore cover a
//! whole time interval, including both ends. See [`Motion`] for assumptions.

mod enclosure;
mod native;

use super::{
    Aabb, BallSweep, BrepSolid, Budget, Error, FaceId, Field, Interference, Length, Stop, charge,
};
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
/// After a split each new midpoint costs one additional unit to check
/// against the parent rates and both poses' errors. A proved contradiction
/// returns [`Error::Invalid`]. Unsampled motion can still violate the bounds.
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
        /// When present, a closed box strictly inside both the target
        /// and the modeled ball at this pose. It can be a single point.
        /// A distance upper bound can prove overlap without locating
        /// any common point. In that case this is `None`.
        witness: Option<Aabb>,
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
    Hit(Option<Aabb>),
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
        self.check(budget, stop, |_, _, placement, budget| {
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
                    return Ok(Check::Hit(Some(witness)));
                }
            }
            Ok(Check::Pending(Reason::Field))
        })
    }

    fn check(
        &self,
        budget: &mut Budget,
        stop: &Stop,
        mut test: impl FnMut(usize, f64, Placement, &mut Budget) -> Result<Check, Error>,
    ) -> Result<Report, Error> {
        let mut queue = VecDeque::from([(self.domain, None::<enclosure::Sample>)]);
        let mut spans = 0;
        let mut unresolved = None;
        while let Some((span, parent)) = queue.pop_front() {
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
            if let Some(previous) = parent {
                charge(budget, stop, 1)?;
                previous.check_child(&sample)?;
            }
            let mut pending = None;
            for (ball, tool) in self.cover.iter().enumerate() {
                charge(budget, stop, 1)?;
                match completed(test(ball, mid, sample.place(*tool)?, budget), stop)? {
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
                    for (lo, hi) in [(a, mid), (mid, b)] {
                        queue
                            .push_back((Extent1d::new(lo, hi).ok_or(Error::Defect)?, Some(sample)));
                    }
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
