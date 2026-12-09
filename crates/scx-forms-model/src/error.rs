// Written for solidcorex. Apache-2.0.
//! Why a cage operation cannot answer.

use core::fmt;

use scx_num::error::{ErrorKind, NumError};

/// Why a cage operation cannot answer. scx-forms carries each cause into its `FormsError`
/// unchanged (`Invalid`, `TooLarge`, `Num`); it is exhaustive so that mapping is checked.
#[derive(Clone, Debug, PartialEq)]
pub enum CageError {
    /// The input does not meet the operation's contract: the operation and the reason, as the
    /// pin words them (its `InvalidInput { operation, reason }`).
    Invalid {
        /// The operation, a path in this crate.
        op: &'static str,
        /// What is wrong with the input.
        why: &'static str,
    },
    /// The answer would exceed one of the operation's size limits (the pin's storage and
    /// memory failures, its point and face caps).
    TooLarge {
        /// The operation, a path in this crate.
        op: &'static str,
    },
    /// A numeric routine refused or failed (the cage projection's covariance eigensystem).
    Num(NumError),
}

impl CageError {
    /// What the caller can do about it (research 62 §1.1).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Invalid { .. } => ErrorKind::Refused,
            Self::TooLarge { .. } => ErrorKind::Unsupported,
            Self::Num(e) => e.kind(),
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Invalid { .. } => "cage_invalid",
            Self::TooLarge { .. } => "cage_too_large",
            Self::Num(_) => "cage_num",
        }
    }
}

impl fmt::Display for CageError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid { op, why } => write!(f, "{op}: {why}"),
            Self::TooLarge { op } => write!(f, "{op}: the answer exceeds its size limit"),
            Self::Num(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for CageError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Num(e) => Some(e),
            _ => None,
        }
    }
}

impl From<NumError> for CageError {
    fn from(e: NumError) -> Self {
        Self::Num(e)
    }
}

/// `Result` with [`CageError`].
pub type Result<T> = core::result::Result<T, CageError>;

/// [`CageError::Invalid`].
pub(crate) const fn invalid(op: &'static str, why: &'static str) -> CageError {
    CageError::Invalid { op, why }
}
