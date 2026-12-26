// Written for solidcorex. Apache-2.0.
//! The lab's placed copies, screw sweeps and bodies side by side ([`scx_lab::moved`], PF9590)
//! on the pin.

use scx_lab::moved::{Moved, Threaded};
use solidcore_ops as ops;
use solidcore_ops::Body;
use solidcore_record::brep::part;

/// How far the pin's screw walls may stray from their screw surfaces (mm): its bodies' tolerance.
const SCREW_WALLS: f64 = 1e-5;

/// The placing `m` as the pin's matrix. `None` where it is no map.
#[must_use]
pub fn matrix(m: &Moved) -> Option<[[f64; 4]; 4]> {
    m.map().map(|a| crate::revolved::rows(&a))
}

/// `t` built on the pin in world coordinates.
///
/// # Errors
///
/// [`ops::Error::Argument`] for a degenerate frame or profile; the pin's sweep's errors.
pub fn screw(t: &Threaded) -> ops::Result<Body> {
    let f = t.section.frame().ok_or(ops::Error::Argument)?;
    let pieces = t.section.profile.pieces().ok_or(ops::Error::Argument)?;
    ops::sweep::screw_sweep(
        &crate::swept::placed(pieces, &f),
        f.origin().to_array(),
        f.y().as_vec().to_array(),
        t.pitch,
        t.turns,
        None,
        SCREW_WALLS,
    )
}

/// The bodies `parts` as one, nothing joined.
///
/// # Errors
///
/// The pin's, writing a body's record or reading the joined one; [`ops::Error::Argument`]
/// where the records do not join.
pub fn bodies(parts: &[Body]) -> ops::Result<Body> {
    let records = parts
        .iter()
        .map(|b| b.to_record().map(|(r, _)| r))
        .collect::<ops::Result<Vec<_>>>()?;
    let all =
        part::compound(&records.iter().collect::<Vec<_>>()).map_err(|_| ops::Error::Argument)?;
    Body::from_record(&all.brep, true).map(|(b, _)| b)
}
