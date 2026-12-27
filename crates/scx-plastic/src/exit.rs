// Written for solidcorex. Apache-2.0.
//! [`Featured`] and [`exit_since`]: the contract run at a plastic feature's exit (R19).

use scx_brep::Brep;
use scx_brep::op::{Cx, Done};
use scx_check::Contacts;

use crate::error::{Feature, FeatureError, Stage, StepName};

/// What a feature returns: [`scx_check::Featured`].
pub use scx_check::Featured;

/// Runs [`scx_check::contract_since`] on the body `done` holds, for a feature that edited
/// `base`, and returns it as [`Featured`]: it proves only what the edit touched when `base` was
/// proved under the same `contacts` (research 74 CF7), and is the whole contract otherwise.
/// Nothing else builds a `Featured`.
///
/// `contacts` says whether an edge of more than two fins may pass, as for `contract`.
/// The feature chooses; there is no default.
///
/// # Errors
///
/// [`FeatureError::Contract`] at `feature`'s [`Stage::Contract`], with the contract's own
/// cause.
pub fn exit_since<C, E>(
    feature: Feature,
    base: &Brep,
    done: Done<C>,
    cx: &mut Cx<'_>,
    contacts: Contacts,
) -> Result<Featured<C>, FeatureError<E>> {
    Featured::prove_since(base, done, cx, contacts).map_err(|cause| FeatureError::Contract {
        step: StepName::new(feature, Stage::Contract),
        cause,
    })
}
