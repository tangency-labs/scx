// Written for solidcorex. Apache-2.0.
//! Why a [`History`](crate::History) refused a step or a query.

use core::fmt;

use scx_brep::Entity;
use scx_num::error::ErrorKind;

/// Why a step does not fit the history it is pushed onto.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Conflict {
    /// The step changes, removes, merges, splits or names as an origin an entity the
    /// history's last body does not hold, or a split piece, coincidence target or
    /// role names an entity missing from the result.
    NotAlive,
    /// The step creates an entity under an id the history's last body holds, or one an
    /// earlier body used: ids are never reused (01 §2.2).
    Reused,
    /// The split lists fewer than two pieces, repeats one or omits its source
    /// even though the source kept its ID. The entity at fault is the source.
    InvalidSplit,
}

impl Conflict {
    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::NotAlive => "not_alive",
            Self::Reused => "reused",
            Self::InvalidSplit => "invalid_split",
        }
    }
}

/// Why a [`History`](crate::History) refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum FateError {
    /// The entity is not one the body at `at` holds: it was never made, was made later, or
    /// had gone by then.
    UnknownEntity {
        /// The entity asked about.
        entity: Entity,
        /// The body it was asked of, by its place in the history (0 is the start).
        at: usize,
    },
    /// A body or step past the history's end.
    StepOutOfRange {
        /// The body or step asked for.
        step: usize,
        /// How many steps the history has (its bodies are `0..=len`).
        len: usize,
    },
    /// A walk asked to go the other way: forward from a later body to an earlier one, or
    /// back from an earlier one to a later.
    Reversed {
        /// The body the walk starts at.
        from: usize,
        /// The body it was asked to reach.
        to: usize,
    },
    /// A pushed step does not fit the history's last body; the history is unchanged.
    Conflict {
        /// The place the step would have taken.
        step: usize,
        /// The entity at fault.
        entity: Entity,
        /// What is wrong with it.
        cause: Conflict,
    },
    /// The history's last body and the body given disagree about an entity.
    Head {
        /// The entity.
        entity: Entity,
        /// Whether the body given holds it (the history's last body then does not).
        in_body: bool,
    },
}

impl FateError {
    /// [`ErrorKind::Refused`]: every cause is the caller naming the wrong entity, step or
    /// body.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::UnknownEntity { .. } => "unknown_entity",
            Self::StepOutOfRange { .. } => "step_out_of_range",
            Self::Reversed { .. } => "reversed",
            Self::Conflict { .. } => "conflict",
            Self::Head { .. } => "head",
        }
    }
}

impl fmt::Display for FateError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownEntity { entity, at } => {
                write!(f, "{entity} is not held by the body at {at}")
            }
            Self::StepOutOfRange { step, len } => {
                write!(f, "{step} is past the history's {len} steps")
            }
            Self::Reversed { from, to } => {
                write!(f, "a walk from {from} cannot reach {to} in that direction")
            }
            Self::Conflict {
                step,
                entity,
                cause,
            } => match cause {
                Conflict::NotAlive => {
                    write!(
                        f,
                        "step {step} names {entity}, which the body it acts on or makes lacks"
                    )
                }
                Conflict::Reused => write!(f, "step {step} creates {entity} under a used id"),
                Conflict::InvalidSplit => {
                    write!(
                        f,
                        "step {step} lists invalid pieces for the split of {entity}"
                    )
                }
            },
            Self::Head { entity, in_body } => {
                if *in_body {
                    write!(
                        f,
                        "the body holds {entity}, the history's last body does not"
                    )
                } else {
                    write!(
                        f,
                        "the history's last body holds {entity}, the body does not"
                    )
                }
            }
        }
    }
}

impl core::error::Error for FateError {}

impl scx_brep::Located for FateError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::UnknownEntity { entity, .. }
            | Self::Conflict { entity, .. }
            | Self::Head { entity, .. } => entity.loci(),
            Self::StepOutOfRange { .. } | Self::Reversed { .. } => Vec::new(),
        }
    }
}
