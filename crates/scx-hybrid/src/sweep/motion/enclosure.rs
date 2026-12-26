// Written for solidcorex. Apache-2.0.
//! Bounds for one time interval, shared by all balls at its midpoint.
use super::{BallSweep, Error, Extent1d, Length, Pose, Rates, ToolBall};
use scx_num::{
    interval::{Ivl, norm3_upper},
    vector3d::Point3,
};

#[derive(Clone, Copy)]
pub(super) struct Sample {
    pose: Pose,
    at: f64,
    rates: Rates,
    translation: f64,
    turn: f64,
}

pub(super) struct Placement {
    /// Encloses all true placements over the span.
    pub(super) outer: BallSweep,
    /// If present, strictly positive radius and contained in the true ball
    /// at the sample time. The time-span padding plays no role here.
    pub(super) inner: Option<BallSweep>,
}

impl Placement {
    // A point of the enclosing sphere strictly outside the body's
    // box is enough. Round inward here. A rounded-out bounding box
    // could protrude even when the whole sphere fits inside.
    pub(super) fn reaches_exterior(&self, bounds: super::Aabb) -> bool {
        let r = Ivl::from(self.outer.radius);
        self.outer
            .from
            .to_array()
            .into_iter()
            .zip(bounds.min.into_iter().zip(bounds.max))
            .any(|(x, (lo, hi))| Ivl::from(x).sub_ulp(r).hi < lo || Ivl::from(x).add_ulp(r).lo > hi)
    }
}

impl Rates {
    // Maximum translation and unit-vector chord for this parameter change.
    fn displacement(self, reach: f64) -> (f64, f64) {
        let bound = |rate: f64| {
            if rate == 0. {
                0.
            } else {
                Ivl::from(rate).mul_ulp(Ivl::from(reach)).hi
            }
        };
        (bound(self.translation), bound(self.rotation).min(2.))
    }
}

// Reject only a strict contradiction. An overflow or a loose inequality
// can conceal a bad rate but cannot make a valid rate fail this check.
fn too_far(a: [f64; 3], b: [f64; 3], limit: Ivl) -> bool {
    let mut squared = Ivl::from(0.);
    for (x, y) in a.into_iter().zip(b) {
        let gap = Ivl::from(x).sub_ulp(Ivl::from(y));
        if gap.mig() > limit.hi {
            return true;
        }
        squared = squared.add_ulp(gap.square());
    }
    squared.lo > limit.square().hi
}

impl Sample {
    pub(super) fn new(pose: Pose, rates: Rates, span: Extent1d, mid: f64) -> Result<Self, Error> {
        if [
            pose.origin_error.mm(),
            pose.basis_error,
            rates.translation,
            rates.rotation,
        ]
        .into_iter()
        .any(|v| !v.is_finite() || v < 0.)
        {
            return Err(Error::Invalid);
        }
        // A rounded midpoint may lie closer to one end, or even on it.
        // Use the farther end, including rounding in both differences.
        let reach = Ivl::new(span.min(), span.max())
            .sub_ulp(Ivl::from(mid))
            .mag();
        let (translation, turn) = rates.displacement(reach);
        if !translation.is_finite() {
            return Err(Error::Unknown);
        }
        Ok(Self {
            pose,
            at: mid,
            rates,
            translation,
            turn,
        })
    }

    // A child midpoint lies in the parent's interval. Compare the
    // returned origins and basis columns, allowing for errors in both.
    // The operator error bounds the error of each column separately.
    pub(super) fn check_child(&self, child: &Self) -> Result<(), Error> {
        let dt = Ivl::from(self.at).sub_ulp(Ivl::from(child.at)).mag();
        let (shift, turn) = self.rates.displacement(dt);
        let (a, b) = (self.pose, child.pose);
        let limit = Ivl::from(shift)
            .add_ulp(Ivl::from(a.origin_error.mm()))
            .add_ulp(Ivl::from(b.origin_error.mm()));
        if too_far(
            a.frame.origin().to_array(),
            b.frame.origin().to_array(),
            limit,
        ) {
            return Err(Error::Invalid);
        }
        let limit = Ivl::from(turn)
            .add_ulp(Ivl::from(a.basis_error))
            .add_ulp(Ivl::from(b.basis_error));
        for (x, y) in [
            (a.frame.x(), b.frame.x()),
            (a.frame.y(), b.frame.y()),
            (a.frame.z(), b.frame.z()),
        ] {
            if too_far(x.as_vec().to_array(), y.as_vec().to_array(), limit) {
                return Err(Error::Invalid);
            }
        }
        Ok(())
    }

    pub(super) fn place(&self, ball: ToolBall) -> Result<Placement, Error> {
        let frame = self.pose.frame;
        let mut coordinates = frame.origin().to_array().map(Ivl::from);
        let basis = [frame.x(), frame.y(), frame.z()];
        for (axis, d) in basis.into_iter().zip(ball.offset.to_array()) {
            for (sum, x) in coordinates.iter_mut().zip(axis.as_vec().to_array()) {
                *sum = sum.add_ulp(Ivl::from(x).mul_ulp(Ivl::from(d)));
            }
        }
        if !coordinates.into_iter().all(Ivl::is_finite) {
            return Err(Error::Unknown);
        }
        let centre = coordinates.map(|x| x.lo.midpoint(x.hi));
        let rounding =
            norm3_upper(coordinates.map(|x| x.sub_ulp(Ivl::from(x.lo.midpoint(x.hi))).mag()));
        let arm = Ivl::from(ball.arm);
        let error = Ivl::from(rounding)
            .add_ulp(Ivl::from(self.pose.origin_error.mm()))
            .add_ulp(arm.mul_ulp(Ivl::from(self.pose.basis_error)));
        let travel = Ivl::from(self.translation).add_ulp(arm.mul_ulp(Ivl::from(self.turn)));
        let radius = Ivl::from(ball.radius);
        let outer = radius.add_ulp(error).add_ulp(travel).hi;
        let inner = radius.sub_ulp(error).lo;
        if !outer.is_finite() {
            return Err(Error::Unknown);
        }
        let p = Point3::from(centre);
        let sphere = |r| BallSweep::new(p, p, Length::from_mm(r));
        Ok(Placement {
            outer: sphere(outer)?,
            inner: if inner > 0. {
                Some(sphere(inner)?)
            } else {
                None
            },
        })
    }
}

impl Pose {
    /// Bound placement error from intervals for the true origin and
    /// rotation. Each column gives one local unit axis in part coordinates
    /// in x, y, z order. The intervals must enclose the intended rigid pose.
    pub fn enclosing(
        frame: scx_num::frame::Frame,
        origin: [Ivl; 3],
        columns: [[Ivl; 3]; 3],
    ) -> Result<Self, Error> {
        fn difference(values: [f64; 3], bounds: [Ivl; 3]) -> Result<f64, Error> {
            let mut gaps = [0.; 3];
            for ((gap, v), axis) in gaps.iter_mut().zip(values).zip(bounds) {
                if !axis.is_finite() {
                    return Err(Error::Invalid);
                }
                *gap = axis.sub_ulp(Ivl::from(v)).mag();
            }
            let error = norm3_upper(gaps);
            if error.is_finite() {
                Ok(error)
            } else {
                Err(Error::Unknown)
            }
        }
        let origin_error = Length::from_mm(difference(frame.origin().to_array(), origin)?);
        // A unit vector has each component bounded by 1. Sum the three
        // column errors to bound its worst-case image displacement.
        let mut basis = Ivl::from(0.);
        for (axis, bounds) in [frame.x(), frame.y(), frame.z()].into_iter().zip(columns) {
            let error = difference(axis.as_vec().to_array(), bounds)?;
            basis = basis.add_ulp(Ivl::from(error));
        }
        if !basis.is_finite() {
            return Err(Error::Unknown);
        }
        Ok(Self {
            frame,
            origin_error,
            basis_error: basis.hi,
        })
    }
}
