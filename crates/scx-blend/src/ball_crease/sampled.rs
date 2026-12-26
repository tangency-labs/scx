// Written for solidcorex. Apache-2.0.
//! The sampled arm of [`DecisionSite::BallsCover`] (row PF7108): whether a ball that folds is
//! traced on, its round to be cut along its crease. It takes the fork's licence (research 105
//! §3.1, R4).
//!
//! [`DecisionSite::BallsCover`]: scx_num::cert::DecisionSite::BallsCover

use core::convert::Infallible;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_surface::blend::{Blend, Section, Size};

use super::{Centres, NoCrease};
use crate::TraceError;

/// Whether the ball of `blend` over the spine parameters `over`, which folds, folds inside its
/// round alone, along one crease of two ends ([`Centres::marched`]): decided before the trace.
/// Not where the edge's normal planes meet before the centre (the march's own fold,
/// `Tracer::folds`), and not for a size or a section other than one ball's.
///
/// # Errors
///
/// The budget's and the stop's, in the value.
// perf: on a ball that folds only: the centre's stations and the crease's march, before the trace
#[allow(clippy::unnecessary_wraps)]
pub(super) fn creases(
    lic: &Licence<'_>,
    blend: &Blend,
    over: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Result<bool, TraceError>>, Infallible> {
    let (Size::Constant(radius), Section::Circle) = (blend.size(), blend.section()) else {
        return Ok(lic.unproved(Ok(false)));
    };
    let found = Centres::resolved(blend, over, radius.mm(), budget, stop).and_then(|c| {
        if c.planes_meet(blend) {
            return Err(NoCrease::Centres);
        }
        c.marched(c.ends()?, stop).map(drop)
    });
    Ok(lic.unproved(match found {
        Ok(()) => Ok(true),
        Err(NoCrease::Halt(cause)) => Err(cause),
        Err(_) => Ok(false),
    }))
}
