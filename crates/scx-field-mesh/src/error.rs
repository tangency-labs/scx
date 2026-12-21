// Written for solidcorex.
//! Preserve the field provider's classification across mesh extraction.
use super::MeshError;
use core::fmt;
use scx_num::error::ErrorKind;

impl MeshError {
    /// Actionable kernel classification. Individual variants retain the cause.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::InvalidInput | Self::IncompleteEdge => ErrorKind::Refused,
            Self::Precision => ErrorKind::Unsupported,
            Self::Budget => ErrorKind::Exhausted,
            Self::Field(e) => e.kind(),
        }
    }
}

impl fmt::Display for MeshError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidInput => f.write_str("invalid field mesh input or sample"),
            Self::Precision => f.write_str("insufficient resolution to mesh the field"),
            Self::Budget => f.write_str("field meshing exceeded a size or work limit"),
            Self::Field(e) => e.fmt(f),
            Self::IncompleteEdge => {
                f.write_str("a crossing lacks a complete ring of incident cells")
            }
        }
    }
}

impl std::error::Error for MeshError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Field(e) => Some(e),
            _ => None,
        }
    }
}
