// Written for solidcorex. Apache-2.0.
//! Whether a profile's walls of the resolution stand in the body made of it (row PF10945).
//!
//! [`Region::new`] keeps a wall that the rounding of its own coordinates may have put under the resolution. The body
//! has other coordinates, and its check allows what those round by. So a maker asks [`Region::stands_in`] with the
//! planes it puts the profile in, before it makes anything, and refuses the profile by the two sides' names; one
//! that puts it in more than planes asks [`Region::stands_unrounded`]. The look goes through the whole outline in
//! each plane, so it is on the caller's budget and stop, and its work is reported also where it refuses.

use core::f64::consts::TAU;

use scx_brep::op::Cx;
use scx_curve::CurveError;
use scx_num::frame::Frame;
use scx_planar::Region;

use crate::error::{Defect, MakeError};
use crate::revolve::Turn;
use crate::sheet_side::turned_about_y;

/// The planes a turn is read in, a whole one: between two of them at most half a step is left to the bound of
/// [`Region::stands_in`].
const STEPS: f64 = 32.0;

/// Each of `regions` in the two planes `ends` above `frame`'s, along its z axis: the ends of a body drawn out of them.
///
/// The regions are looked at in one step, on one grant of the budget: what the first ones took is not there for the
/// next.
///
/// # Errors
///
/// [`Refusal::Profile`](crate::Refusal::Profile) for a wall that is one place there; the stop, or the budget run out,
/// before that is known.
pub fn stands_at(
    regions: &[Region],
    frame: &Frame,
    ends: [f64; 2],
    cx: &mut Cx<'_>,
) -> Result<(), MakeError> {
    let [lo, hi] = ends.map(|h| above(frame, h));
    let frames = lo.zip(hi).map(|(lo, hi)| [lo, hi]);
    in_all(regions, frames.as_ref().map(<[_; 2]>::as_slice), 0.0, cx)
}

/// Each of `regions` in `frame`'s plane, as [`stands_at`].
///
/// # Errors
///
/// As [`stands_at`].
pub(crate) fn stands_flat(
    regions: &[Region],
    frame: &Frame,
    cx: &mut Cx<'_>,
) -> Result<(), MakeError> {
    let at = above(frame, 0.0);
    in_all(regions, at.as_ref().map(core::slice::from_ref), 0.0, cx)
}

/// `frame` moved `h` along its z axis.
fn above(frame: &Frame, h: f64) -> Option<Frame> {
    let z = frame.z().as_vec();
    Frame::new(frame.origin() + z * h, z, frame.x().as_vec())
}

/// `region` turned about `frame`'s y axis by `turn`.
///
/// # Errors
///
/// As [`stands_at`].
pub(crate) fn stands_turned(
    region: &Region,
    frame: &Frame,
    turn: Turn,
    cx: &mut Cx<'_>,
) -> Result<(), MakeError> {
    cx.stop.check()?;
    if region.told_by_rounding() == 0 {
        return Ok(());
    }
    let (from, to) = match turn {
        Turn::Full => (0.0, TAU),
        Turn::Partial { from, to } => (from, to),
    };
    let steps = ((to - from) / TAU * STEPS).ceil().clamp(1.0, STEPS);
    let step = (to - from) / steps;
    let frames = (0..=STEPS as u32)
        .map(f64::from)
        .take_while(|&k| k <= steps)
        .map(|k| turned_about_y(frame, from + k * step))
        .collect::<Option<Vec<_>>>();
    let regions = core::slice::from_ref(region);
    in_all(regions, frames.as_deref(), 0.5 * step, cx)
}

/// Each of `regions` in every one of `frames`, on one meter, whose sum is reported on every way out.
fn in_all(
    regions: &[Region],
    frames: Option<&[Frame]>,
    turned: f64,
    cx: &mut Cx<'_>,
) -> Result<(), MakeError> {
    let (mut budget, stop) = (cx.budget(), cx.stop);
    let mut pay = |units| {
        stop.check()?;
        budget
            .charge(units)
            .map_err(|e| MakeError::Defect(Defect::Curve(CurveError::Exhausted(e))))
    };
    let stand = regions.iter().try_for_each(|region| {
        stop.check()?;
        match frames {
            Some(frames) => region.stands_in_paid(frames, turned, &mut pay)??,
            None => {
                region.stands_unrounded()?;
            }
        }
        Ok(())
    });
    cx.scratch.note_charged(budget.used());
    stand
}
