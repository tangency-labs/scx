// Written for solidcorex. Apache-2.0.
//! Why a Forms operation cannot answer.

use core::fmt;

use scx_forms_model::CageError;
use scx_num::budget::Exhausted;
use scx_num::error::{ErrorKind, NumError};
use scx_num::regularized::RegularizedError;
use scx_nurbs::NurbsError;
use scx_nurbs_surface::NurbsSurfaceError;
use scx_nurbs_surface::coons::CoonsError;
use scx_nurbs_surface::fit::SurfaceFitError;
use scx_surface::SurfaceError;

/// Why a Forms operation cannot answer.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum FormsError {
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
    /// The work budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the query (the pin's `Form selection cancelled`).
    Cancelled,
    /// The shared Coons blend refused.
    Coons(CoonsError),
    /// A NURBS surface could not be built or evaluated.
    Surface(NurbsSurfaceError),
    /// A NURBS curve or knot vector could not be built or evaluated.
    Nurbs(NurbsError),
    /// A numeric routine refused or failed (the cage projection's covariance eigensystem).
    Num(NumError),
    /// A surface's nearest-point search failed (`Surface::invert`); its budget running out
    /// is [`FormsError::Exhausted`].
    Search(SurfaceError),
    /// The damped least squares fit of an edit refused its system (the pin's
    /// `regularized_fit` refusals, which it passed on as they were).
    Fit(RegularizedError),
    /// A grid interpolation refused its samples (the cage's cubic tensor fit).
    Interpolation(SurfaceFitError),
}

impl FormsError {
    /// What the caller can do about it (research 62 §1.1).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Invalid { .. } => ErrorKind::Refused,
            Self::TooLarge { .. } => ErrorKind::Unsupported,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Cancelled => ErrorKind::Cancelled,
            Self::Coons(e) => e.kind(),
            Self::Surface(e) => e.kind(),
            Self::Nurbs(e) => e.kind(),
            Self::Num(e) => e.kind(),
            Self::Search(e) => e.kind(),
            Self::Fit(e) => e.kind(),
            Self::Interpolation(e) => e.kind(),
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Invalid { .. } => "forms_invalid",
            Self::TooLarge { .. } => "forms_too_large",
            Self::Exhausted(_) => "forms_exhausted",
            Self::Cancelled => "forms_cancelled",
            Self::Coons(_) => "forms_coons",
            Self::Surface(_) => "forms_surface",
            Self::Nurbs(_) => "forms_nurbs",
            Self::Num(_) => "forms_num",
            Self::Search(_) => "forms_search",
            Self::Fit(_) => "forms_fit",
            Self::Interpolation(_) => "forms_interpolation",
        }
    }
}

impl fmt::Display for FormsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid { op, why } => write!(f, "{op}: {why}"),
            Self::TooLarge { op } => write!(f, "{op}: the answer exceeds its size limit"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Cancelled => f.write_str("Form selection cancelled"),
            Self::Coons(e) => write!(f, "{e}"),
            Self::Surface(e) => write!(f, "{e}"),
            Self::Nurbs(e) => write!(f, "{e}"),
            Self::Num(e) => write!(f, "{e}"),
            Self::Search(e) => write!(f, "{e}"),
            Self::Fit(e) => write!(f, "{e}"),
            Self::Interpolation(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for FormsError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Coons(e) => Some(e),
            Self::Surface(e) => Some(e),
            Self::Nurbs(e) => Some(e),
            Self::Num(e) => Some(e),
            Self::Search(e) => Some(e),
            Self::Fit(e) => Some(e),
            Self::Interpolation(e) => Some(e),
            _ => None,
        }
    }
}

impl From<CageError> for FormsError {
    fn from(e: CageError) -> Self {
        match e {
            CageError::Invalid { op, why } => Self::Invalid { op, why },
            CageError::TooLarge { op } => Self::TooLarge { op },
            CageError::Num(e) => Self::Num(e),
        }
    }
}

impl From<Exhausted> for FormsError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<CoonsError> for FormsError {
    fn from(e: CoonsError) -> Self {
        Self::Coons(e)
    }
}

impl From<NurbsSurfaceError> for FormsError {
    fn from(e: NurbsSurfaceError) -> Self {
        Self::Surface(e)
    }
}

impl From<NurbsError> for FormsError {
    fn from(e: NurbsError) -> Self {
        Self::Nurbs(e)
    }
}

impl From<NumError> for FormsError {
    fn from(e: NumError) -> Self {
        Self::Num(e)
    }
}

impl From<SurfaceError> for FormsError {
    fn from(e: SurfaceError) -> Self {
        match e {
            SurfaceError::Exhausted(e) => Self::Exhausted(e),
            e => Self::Search(e),
        }
    }
}

impl From<SurfaceFitError> for FormsError {
    fn from(e: SurfaceFitError) -> Self {
        Self::Interpolation(e)
    }
}

impl From<RegularizedError> for FormsError {
    fn from(e: RegularizedError) -> Self {
        Self::Fit(e)
    }
}

/// `Result` with [`FormsError`].
pub type Result<T> = core::result::Result<T, FormsError>;

/// [`FormsError::Invalid`].
pub(crate) const fn invalid(op: &'static str, why: &'static str) -> FormsError {
    FormsError::Invalid { op, why }
}
