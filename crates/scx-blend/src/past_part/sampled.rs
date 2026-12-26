// Written for solidcorex. Apache-2.0.
//! The sampled arm of [`DecisionSite::PartEnd`] (rows PF5459, PF6593): the columns filled where the
//! places that could change the answer are not all known. It takes the fork's licence
//! (research 105 §3.1, R4).
//!
//! [`DecisionSite::PartEnd`]: scx_num::cert::DecisionSite::PartEnd

use scx_num::cert::{Licence, Unproved};

use crate::insert::InsertError;

/// The columns the pin's spans and the known places all name ([`Owed::PartEnd`]): `named` is
/// [`agreed`](super::agreed)'s answer, which the fork's gate has asked for already.
///
/// [`Owed::PartEnd`]: scx_num::cert::Owed::PartEnd
#[allow(clippy::unnecessary_wraps)] // the shape a fork's sampled arm returns (L7)
pub(super) fn filled(
    licence: &Licence<'_>,
    named: Option<Vec<bool>>,
) -> Result<Unproved<Option<Vec<bool>>>, InsertError> {
    Ok(licence.unproved(named))
}
