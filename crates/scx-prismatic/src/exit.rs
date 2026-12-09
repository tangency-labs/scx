// Written for solidcorex. Apache-2.0.
//! [`Featured`], [`exit`] and [`exit_since`]: the contract run at a feature's exit (R19),
//! and [`contacts_of`], the contacts a Boolean feature's result is proved under.

use scx_brep::Brep;
use scx_brep::op::{Cx, Done};
use scx_check::{Contacts, ContractError, Proved, contract, contract_since};

use crate::error::{FeatureError, Stage, StepName};
use crate::params::Feature;

/// What a feature returns: [`scx_check::Featured`], with this crate's [`crate::Cause`] as the
/// default cause.
pub type Featured<C = crate::Cause> = scx_check::Featured<C>;

/// The contacts a feature that ends in a Boolean (a cut, a pocket, a hole, up to next, a
/// pattern) proves its result under, read from the result itself (PF1253): where it has an
/// edge of more than two fins, the material meets itself along that line (a pinched
/// profile's island touching the pocket's wall, a hole tangent to a side from inside: BO31),
/// and the body is a solid when the fins are in strict radial order, so
/// [`Contacts::Radial`]; otherwise [`Contacts::Refused`], whose verdict on such a body is the
/// same and whose kept proof lets the next edit prove only what it touched. Chosen up front
/// from the body's topology, one pass over its edges; never after a refusal. The pin builds
/// these bodies too, with two coincident edges on the line and the contact unrecorded. Later
/// operations that cannot take a contact refuse it by name (`BO31c`: offset, shell, blends,
/// local edits, the STEP reader).
#[must_use]
pub fn contacts_of(body: &Brep) -> Contacts {
    if body.edges().any(|e| e.fins().len() > 2) {
        Contacts::Radial
    } else {
        Contacts::Refused
    }
}

/// Runs [`scx_check::contract`] on the body `done` holds and returns it as [`Featured`].
/// A feature that makes its body from nothing ends here; one that edits a body ends in
/// [`exit_since`]. Nothing else builds a `Featured`.
///
/// `contacts` says whether an edge of more than two fins may pass, as for `contract`.
/// The feature chooses; there is no default.
///
/// # Errors
///
/// [`FeatureError::Contract`] at `feature`'s [`Stage::Contract`], with the contract's own
/// cause.
pub fn exit<C, E>(
    feature: Feature,
    done: Done<C>,
    cx: &mut Cx<'_>,
    contacts: Contacts,
) -> Result<Featured<C>, FeatureError<E>> {
    finish(feature, done, |body| contract(body, cx, contacts))
}

/// As [`exit`], for a feature that edited `base`: [`scx_check::contract_since`] proves only
/// what the edit touched when `base` was proved under the same `contacts` (research 74
/// CF7), and is the whole contract otherwise.
///
/// # Errors
///
/// As [`exit`].
pub fn exit_since<C, E>(
    feature: Feature,
    base: &Brep,
    done: Done<C>,
    cx: &mut Cx<'_>,
    contacts: Contacts,
) -> Result<Featured<C>, FeatureError<E>> {
    finish(feature, done, |body| {
        contract_since(body, base, cx, contacts)
    })
}

fn finish<C, E>(
    feature: Feature,
    done: Done<C>,
    prove: impl FnOnce(&Brep) -> Result<Proved, ContractError>,
) -> Result<Featured<C>, FeatureError<E>> {
    let Done {
        body,
        changes,
        report,
    } = done;
    let proved = prove(&body).map_err(|cause| FeatureError::Contract {
        step: StepName::new(feature, Stage::Contract),
        cause,
    })?;
    Ok(Featured::new(proved, changes, report))
}
