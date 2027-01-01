// Written for solidcorex. Apache-2.0.
//! The sampled arms of scx-offset's sites: each takes the fork's [`Licence`] (site lint L8).

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_num::extent1d::Extent1d;
use scx_surface::Surface;

use crate::error::OffsetError;
use crate::stations::{Parting, breaks_and_middles, faces_moved, moved_breaks};

/// The sampled arm of `BoundSite::ThickenSweep` (`thicken`, row PF4462, ruled 12-15): a group
/// of faces on one spline surface is not swept, so nothing is proved of its layers meeting
/// away from a fold: the sweep is owed (`Owed::ThickenSweep`). Each face's fold is still
/// tested, by its layer's own offset (`Read::layer`, the fit's fold check over the face's box), as the pin tests each face's
/// offset as it is made (`refuse_singular_or_folding_offset`).
///
/// # Errors
///
/// None: the route is chosen, never refused.
// the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
#[allow(clippy::unnecessary_wraps)]
pub(crate) const fn unswept(
    lic: &Licence<'_>,
) -> Result<Unproved<Result<(), OffsetError>>, core::convert::Infallible> {
    Ok(lic.unproved(Ok(())))
}

/// The sampled arm of `DecisionSite::PartingSamples` (`thicken`'s near-G1 read, rows `PF4144`,
/// `PF4188`): how far the two faces of an edge `(curve, interval)`, each moved `reach` along
/// its natural normal, part across it, read at the edge's breaks
/// ([`crate::stations::moved_breaks`]) and at the middles of the spans between them, the
/// stations the meet would be fitted on. The edge is smooth where every read is within the
/// zone `tol`, and in the pin's tangent sector ([`crate::smooth::near_tangent`]) where every
/// read is. A parting between the reads is not seen (`Owed::PartingSamples`; Prove encloses it
/// over the whole edge, [`crate::stations::parting`]). `None` with no two pcurves or where a
/// normal is not defined. Only for a joint whose normals agree at its ends and its middle; any other
/// is proved, as the middle has shown already that it parts.
///
/// # Errors
///
/// The route is chosen, never refused. The read's own: [`OffsetError::Exhausted`] (one unit a
/// point, and [`moved_breaks`]') and [`OffsetError::Stopped`].
// the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
#[allow(clippy::unnecessary_wraps)]
pub(crate) fn parting(
    lic: &Licence<'_>,
    (curve, interval): (&Curve, Extent1d),
    faces: Option<[(&Surface, &scx_curve::Curve2); 2]>,
    (reach, tol): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Result<Option<Parting>, OffsetError>>, core::convert::Infallible> {
    let mut read = || {
        let Some(faces) = faces else {
            return Ok(None);
        };
        let breaks = moved_breaks(curve, faces, interval, budget, stop)?;
        let (mut widest, mut at, mut sector) = (0.0_f64, interval.min(), true);
        for t in breaks_and_middles(&breaks, (interval.min(), interval.max())) {
            stop.check().map_err(|_| OffsetError::Stopped)?;
            budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
            let Some((ma, mb)) = faces_moved(faces, reach, t) else {
                return Ok(None);
            };
            let apart = (ma - mb).length();
            if apart > widest {
                (widest, at) = (apart, t);
            }
            sector &= crate::smooth::near_tangent(ma, mb, tol);
        }
        Ok(Some(Parting {
            smooth: widest <= tol,
            widest,
            at,
            sector,
        }))
    };
    Ok(lic.unproved(read()))
}
