// Written for solidcorex.
//! Why a read refuses a file. A body that cannot be read is not an error: it is
//! [`Skipped`](crate::Skipped) with its reason, and the rest of the file is read.

use core::fmt;

use scx_num::error::{ErrorKind, chain};
use scx_p21::P21Error;

use crate::units::MissingUnits;

/// Why a file cannot be read.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum StepError {
    /// A representation that lists a body has a context that names no length unit, or no plane
    /// angle unit, and the caller assumed none for what is missing.
    NoUnits {
        /// The first such representation (entity id), in id order.
        representation: u64,
        /// What its context lacks.
        missing: MissingUnits,
    },
    /// A representation context names two different length units, or two different plane angle
    /// units, so the file does not say which one its numbers are in.
    ConflictingUnits {
        /// The context (entity id).
        context: u64,
        /// Which unit is named twice.
        which: MissingUnits,
    },
    /// The units the caller assumed are not finite and positive.
    BadAssumedUnits,
    /// No representation lists the file's topology, so it is read in the file's one 3D
    /// geometric representation context (the pin's read of unlisted topology); the file has
    /// several, so which units its numbers are in is not said, or it has none and the caller
    /// assumed no units.
    UnlistedContext {
        /// The file's 3D geometric representation contexts (entity ids, in id order): several,
        /// or none.
        contexts: Vec<u64>,
    },
    /// No representation lists the file's topology, so it is read in the file's one 3D
    /// geometric representation context; that context names no length unit, or no plane angle
    /// unit, and the caller assumed none for what is missing (the unlisted [`Self::NoUnits`]).
    UnlistedNoUnits {
        /// The context (entity id).
        context: u64,
        /// What it lacks.
        missing: MissingUnits,
    },
    /// The file's product structure cannot be read.
    Structure(Box<P21Error>),
}

impl StepError {
    /// The class of the error (01 §5).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::NoUnits { .. }
            | Self::ConflictingUnits { .. }
            | Self::BadAssumedUnits
            | Self::UnlistedContext { .. }
            | Self::UnlistedNoUnits { .. } => ErrorKind::Refused,
            Self::Structure(e) => e.kind(),
        }
    }

    /// The stable name of the cause, unique in the crate: with the kind, the error's signature.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::NoUnits { .. } => "no_units",
            Self::ConflictingUnits { .. } => "conflicting_units",
            Self::BadAssumedUnits => "bad_assumed_units",
            Self::UnlistedContext { .. } => "unlisted_context",
            Self::UnlistedNoUnits { .. } => "unlisted_no_units",
            Self::Structure(e) => e.name(),
        }
    }

    /// The error with its causes on one line.
    pub fn one_line(&self) -> impl fmt::Display + '_ {
        chain(self)
    }
}

impl fmt::Display for StepError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoUnits {
                representation,
                missing,
            } => write!(
                f,
                "the representation context of #{representation} names no {}; \
                 assume units explicitly to read it",
                missing.describe()
            ),
            Self::ConflictingUnits { context, which } => write!(
                f,
                "the representation context #{context} names two different {}",
                which.describe_plural()
            ),
            Self::BadAssumedUnits => f.write_str("the assumed units are not finite and positive"),
            Self::UnlistedContext { contexts } if contexts.is_empty() => f.write_str(
                "no representation lists the file's topology and the file has no 3D geometric \
                 representation context; assume units explicitly to read it",
            ),
            Self::UnlistedContext { contexts } => {
                write!(
                    f,
                    "no representation lists the file's topology and the file has {} 3D geometric \
                     representation contexts (",
                    contexts.len()
                )?;
                for (i, c) in contexts.iter().enumerate() {
                    write!(f, "{}#{c}", if i == 0 { "" } else { ", " })?;
                }
                f.write_str("), so which units it is in is not said")
            }
            Self::UnlistedNoUnits { context, missing } => write!(
                f,
                "no representation lists the file's topology and its one 3D geometric \
                 representation context #{context} names no {}; assume units explicitly to \
                 read it",
                missing.describe()
            ),
            Self::Structure(_) => f.write_str("the product structure cannot be read"),
        }
    }
}

impl std::error::Error for StepError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Structure(e) => Some(e.as_ref()),
            _ => None,
        }
    }
}

impl From<P21Error> for StepError {
    fn from(e: P21Error) -> Self {
        Self::Structure(Box::new(e))
    }
}
