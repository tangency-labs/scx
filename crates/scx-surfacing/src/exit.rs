// Written for solidcorex. Apache-2.0.
//! [`Featured`] and [`exit_since`]: the contract run at a surfacing feature's exit (R19);
//! [`Finished`]: a feature's result where the body may be a sheet, which has no contract.

use std::borrow::Cow;

use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{Brep, Changes};
use scx_check::Contacts;

use crate::error::{Feature, FeatureError, Stage, StepName};

/// What a feature returns: [`scx_check::Featured`].
pub use scx_check::Featured;

/// What a feature that takes solids and sheets returns ([`crate::fair::fair_faces`],
/// [`crate::fill::patch_edges`]). The feature decides which from the body's geometry.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum Finished<C> {
    /// A solid, proved at the exit.
    Solid(Featured<C>),
    /// A sheet, as a stitch of sheets returns it: records consistent, no contract (a sheet
    /// bounds no material).
    Sheet(Done<C>),
}

impl<C> Finished<C> {
    /// The proved solid, when the result is one.
    #[must_use]
    pub const fn solid(&self) -> Option<&Featured<C>> {
        match self {
            Self::Solid(f) => Some(f),
            Self::Sheet(_) => None,
        }
    }

    /// The report.
    #[must_use]
    pub const fn report(&self) -> &Report<C> {
        match self {
            Self::Solid(f) => &f.report,
            Self::Sheet(d) => &d.report,
        }
    }
}

impl<C> Outcome for Finished<C> {
    fn body(&self) -> &Brep {
        match self {
            Self::Solid(f) => f.body.body(),
            Self::Sheet(d) => &d.body,
        }
    }

    fn changes(&self) -> Cow<'_, Changes> {
        match self {
            Self::Solid(f) => Cow::Borrowed(&f.changes),
            Self::Sheet(d) => Cow::Borrowed(&d.changes),
        }
    }

    fn warnings(&self) -> Cow<'_, [scx_brep::op::Warning]> {
        match self {
            Self::Solid(f) => Cow::Borrowed(&f.report.warnings),
            Self::Sheet(d) => Cow::Borrowed(&d.report.warnings),
        }
    }

    fn into_body(self) -> Brep {
        match self {
            Self::Solid(f) => f.body.into_body(),
            Self::Sheet(d) => d.body,
        }
    }
}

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
