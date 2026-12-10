// Written for solidcorex. Apache-2.0.
//! Whether a free-form path bends tighter than a profile square to it reaches (PF1091): the
//! skinned route's rule ([`crate::sweep_point_path`]), decided up front before any station is
//! placed.
//!
//! A section square to the path turns, as it moves along, about the path's centre of
//! curvature: a profile point `d` off the path in the section moves at `1 - κ (d · N)` times
//! the path's speed (the rotation-minimising frame, `N` the principal normal). Where `d · N`
//! reaches the radius of curvature `1 / κ`, the walls stop and fold back. The exact sweep
//! refuses an arc whose radius is not more than the zone beyond the profile's reach
//! (`scx_make`'s `clear_of_axes`, [`Refusal::TightArc`]); here each piece of the path is held
//! to the same rule:
//!
//! - **a line** never bends;
//! - **an arc** by its radius, exactly as the exact sweep reads it;
//! - **a free-form span** by its greatest curvature, a certified branch and bound
//!   ([`scx_curve::Curve::greatest`] with [`Measure::Curvature`]): the search gives a value met
//!   on the span and proves no curvature above it by more than its gap. The span is clear
//!   only when that proof puts every radius of curvature more than the zone beyond the reach;
//!   otherwise it is [`Refusal::TightArc`], its `radius` the least radius of curvature met.
//!   The gap is a quarter of the zone, read as a radius at the limit, so a span refused
//!   without being proved tight reaches within a quarter of the zone of the limit, a tie at
//!   the resolution. No sample decides: the answer is certified, and owes nothing.
//!
//! The reach is the profile's farthest point from the path at its largest scale, the same
//! isotropic reach the exact sweep reads (a twist or a turning frame may point it any way).
//! The pin has no such check: its curve sweep skins the stations whatever the bend (beyond
//! the pin, 04 12-06).

use scx_curve::{Curve, Measure};
use scx_make::{MakeError, Refusal};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use std::sync::Arc;

use crate::fold::{Fold, SweepFold};
use crate::path_sweep::PathSweepCause;
use crate::point_path::PathCause;
use crate::space_path::{PathSeg, SpaceBezier};

/// What [`clear_of_bends`] found: the folds let through, and each piece's curvature bound.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Bends {
    /// The pieces that bend too tightly, under [`SweepFold::Allow`], in path order.
    pub(crate) folds: Vec<Fold>,
    /// Each piece's greatest curvature, proved (1/mm): a line's 0, an arc's its radius's
    /// inverse, a free-form span's the search's value plus its gap.
    pub(crate) most: Vec<f64>,
}

/// Every piece of `segs` bends about a radius more than `zone` beyond `reach` (module docs);
/// under [`SweepFold::Allow`] each piece that does not is returned as a [`Fold`] instead of
/// refused, in path order (empty when the path is clear), with each piece's proved greatest
/// curvature ([`Bends`]).
///
/// # Errors
///
/// [`Refusal::TightArc`] (`piece` the segment) under [`SweepFold::Refuse`], or
/// [`PathSweepCause::Bend`] when the search for a span's greatest curvature gives no answer
/// (its budget, a stop, a span that stops).
pub(crate) fn clear_of_bends(
    segs: &[PathSeg],
    reach: f64,
    zone: f64,
    fold: SweepFold,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bends, PathSweepCause> {
    // a curvature at or above this reaches within the zone of the centre of curvature
    let limit = 1.0 / (reach + zone);
    let mut folds = Vec::new();
    let mut most = Vec::with_capacity(segs.len());
    let mut tight = |f: Fold| match fold {
        SweepFold::Refuse => Err(PathSweepCause::Make(MakeError::Refused(
            Refusal::TightArc {
                piece: f.piece,
                radius: f.radius,
                reach,
            },
        ))),
        SweepFold::Allow => {
            folds.push(f);
            Ok(())
        }
    };
    for (i, seg) in segs.iter().enumerate() {
        match *seg {
            PathSeg::Line { .. } => most.push(0.0),
            PathSeg::Arc {
                a, centre, axis, ..
            } => {
                let d = a - centre;
                let off = axis
                    .normalized()
                    .map(|k| d - k.as_vec() * k.as_vec().dot(d));
                let radius = off.map_or(f64::NAN, Vec3::length);
                most.push(1.0 / radius * (1.0 + gamma(8)));
                if radius.is_nan() || radius - reach <= zone {
                    tight(Fold {
                        piece: i,
                        radius,
                        reach,
                        at: a,
                        toward: off.and_then(|o| (-o).normalized()).map(UnitVec3::as_vec),
                    })?;
                }
            }
            PathSeg::Bezier(b) => {
                let curve = curve_of(&b).ok_or(PathCause::Interval)?;
                // a quarter of the zone, as a radius at the limit
                let gap = 0.25 * zone * limit * limit;
                let over = Extent1d::new(0.0, 1.0).ok_or(PathSweepCause::Station)?;
                let found = curve
                    .greatest(over, Measure::Curvature, gap, budget, stop)
                    .map_err(PathSweepCause::Bend)?;
                most.push(found.value + gap);
                if found.value.is_nan() || found.value + gap >= limit {
                    let jet = curve.jet::<2>(found.at, Approach::Above);
                    let [d1, d2] = jet.d;
                    let along = d1.length_squared();
                    let toward = (along > 0.0)
                        .then(|| d2 - d1 * (d1.dot(d2) / along))
                        .and_then(Vec3::normalized)
                        .map(UnitVec3::as_vec);
                    tight(Fold {
                        piece: i,
                        radius: 1.0 / found.value,
                        reach,
                        at: jet.point,
                        toward,
                    })?;
                }
            }
        }
    }
    Ok(Bends { folds, most })
}

/// The first piece of `segs` whose curvature met at its start is already at or past the limit
/// for `reach` (the limit [`clear_of_bends`] holds every piece to): a tight bend found without
/// the certified search. Read first for an oblique profile (PF2693), whose reach through its
/// lean may be so large that the search would spend its gap, a quarter of the zone as a
/// radius at a limit near zero, proving what one point shows.
pub(crate) fn tight_at_a_start(segs: &[PathSeg], reach: f64, zone: f64) -> Option<usize> {
    let limit = 1.0 / (reach + zone);
    segs.iter().position(|seg| match *seg {
        PathSeg::Line { .. } => false,
        PathSeg::Arc {
            a, centre, axis, ..
        } => {
            let d = a - centre;
            axis.normalized()
                .map(|k| (d - k.as_vec() * k.as_vec().dot(d)).length())
                .is_some_and(|radius| radius - reach <= zone)
        }
        PathSeg::Bezier(b) => curve_of(&b).is_some_and(|curve| {
            let [d1, d2] = curve.jet::<2>(0.0, Approach::Above).d;
            {
                let speed = d1.length();
                d1.cross(d2).length() >= limit * speed * speed * speed
            }
        }),
    })
}

/// The span as a curve on `[0, 1]`: one Bezier piece of its degree, rational with its weights.
fn curve_of(b: &SpaceBezier) -> Option<Curve> {
    let n = b.degree();
    let knots: Vec<f64> = core::iter::repeat_n(0.0, n + 1)
        .chain(core::iter::repeat_n(1.0, n + 1))
        .collect();
    let knots = KnotVector::new(n, knots).ok()?;
    let weighted = b.ctrl().iter().map(|&[x, y, z, _]| [x, y, z]).collect();
    let weights = b.ctrl().iter().map(|&[.., w]| w).collect();
    let c = NurbsCurve::from_homogeneous(knots, weighted, weights).ok()?;
    Some(Curve::Nurbs(Arc::new(c)))
}
