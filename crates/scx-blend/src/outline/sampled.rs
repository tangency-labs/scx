// Written for solidcorex. Apache-2.0.
//! The sampled arm of the decision site [`DecisionSite::NetOwnPlane`] (row `PF7782`): a net
//! proved neither on nor off the plane its face's corners span is taken for that plane where
//! every point tried on it ([`crate::own_plane::of_net`]) lies within half the zone of it
//! (`Resolution::approx`).
//!
//! [`DecisionSite::NetOwnPlane`]: scx_num::cert::DecisionSite::NetOwnPlane

use scx_num::cert::{Licence, Unproved};

use crate::InsertError;

/// Whether the round keeps the rim: `seen`, whether every point tried on such nets is on its
/// plane. It does not fail (the fork's arm returns a `Result`).
#[allow(clippy::unnecessary_wraps)]
pub(super) fn keeps(licence: &Licence<'_>, seen: bool) -> Result<Unproved<bool>, InsertError> {
    Ok(licence.unproved(seen))
}
