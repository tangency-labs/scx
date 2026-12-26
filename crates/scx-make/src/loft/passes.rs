// Written for solidcorex. Apache-2.0.
//! Whether a loft's whole skin passes through itself (rows `PF10009`, `PF10010`, `PF10040`): the
//! walls are one surface, so a wall that crosses another, anywhere, and a wall that crosses itself
//! are one question ([`NurbsSurface::crosses_itself`]).
//!
//! What [`super::crossing`] asks before it is cheaper and names its cause: neighbours that change
//! places along their rail, a wall through its own centre, slices that turn over. None of them sees
//! two walls that share no rail, a wall whose section runs over itself between two sections that
//! do not, or a loft whose heights rise past a section and come back through the wall below it.
//!
//! A refusal is a proof: one part of the skin goes through another and out by more than twice the
//! zone on both sides. A crossing smaller than that is no reason to refuse. The search for it is by
//! samples: a loft where it finds nothing is built as before, and no claim.

use scx_num::budget::Stop;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;

use super::error::{LoftError, LoftRefusal};

/// Refuses `skin` where it is proved to pass through itself.
pub(super) fn passes(skin: &NurbsSurface<3>, zone: f64, stop: &Stop) -> Result<(), LoftError> {
    let found = skin
        .crosses_itself(zone, stop)
        .map_err(LoftError::Stopped)?;
    let Some(found) = found else {
        return Ok(());
    };
    let [at, _] = found.at;
    let place = skin
        .point(at, [Approach::Above; 2])
        .map_or(Point3::ORIGIN, Point3::from_array);
    Err(LoftError::Refused(LoftRefusal::PassesThrough {
        place,
        by: found.by,
    }))
}
